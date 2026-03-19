!  +----------------------------------------------------------------+
!  |                                                                |
!  |  Author  : Joe McNease                                         |
!  |  Contact : joemcnease11@gmail.com, jdmcnease@uh.edu,           |
!  |            936-648-5138                                        |
!  |                                                                |
!  |  Solves isotropic poroelastic wave equation from Biot (1956a)  |
!  |  using a staggered-grid finite-difference method pioneered by  |
!  |  Madariaga (1976) and popularized by Vireaux (1984, 1986).     |
!  |  The FD stencil [O(dt^2, dx^4)] here follows Levander (1988).  |
!  |                                                                |
!  +---------------------------------------------------------------*/
program poroelastic

    use, intrinsic :: iso_fortran_env, only: sp=>real32, dp=>real64

    implicit none

    ! Choose precision (sp => single precision, dp => double precision)
    integer, parameter  :: rp = sp

    real(rp), parameter :: PI = 2.0*asin(1.0)

    ! PML parameters
    real(rp), parameter :: N = 2, Rc = 0.001, kappax = 1, kappaz = 1

    ! Declarations
    logical  :: use_pml_l, use_pml_r, use_pml_t, use_pml_b, use_free_surf, &
                save_vx, save_vz, save_vxf, save_vzf, save_Pf, exists
    integer  :: nx, nz, nt, saveint, isx, isz, stftype, srctype, nrec, &
                npml, it, i, j, ir, io, ios, num_threads
    real(rp) :: dx, dz, dt, sx, sz, f0, amp, t0,              &
                dvxdx, dvzdz, dvxdz, dvzdx, dvxfdx, dvzfdz,   &
                dPfdx, dPfdz, dtxxdx, dtzzdz, dtxzdz, dtxzdx, &
                dtzzdx, dtxxdz, dxidx, dxidz, vftemp,         &   
                vxfcoeff, vzfcoeff, rhocoeff, srccoeff,       &
                lambdaav, muav, rhoav, rhofav, rhowav, Kav,   &
                Mav, aav, axav, azav, bxav, bzav, c0, c1,     &
                ampfactor, l2mu, t, alpha, d0, alphamax,      &
                xtemp, ztemp, xpml, zpml, xtot, ztot,         &
                distmin, dist, cfl, h, cp, VF, VS
    character(256) :: rec_loc_file, fmtspec, save_rec_dir, output_dir, &
                      opth_vx, opth_vz, opth_vxf, opth_vzf, opth_Pf, opth_gen
    integer, allocatable  :: ixrec(:), izrec(:)
    real(rp), allocatable :: xrec(:), zrec(:), seis_vx(:,:), seis_vz(:,:),    &
        seis_vxf(:,:), seis_vzf(:,:), seis_pf(:,:), K(:,:), a(:,:), M(:,:),   &
        mu(:,:), vx(:,:), vz(:,:), Pf(:,:), xi(:,:), ax(:,:), bx(:,:),        &
        az(:,:), bz(:,:), rho(:,:), eta(:,:), vxf(:,:), vzf(:,:), txx(:,:),   &
        tzz(:,:), txz(:,:), exx(:,:), ezz(:,:), exz(:,:), phi0(:,:),          &
        rhow(:,:), rhof(:,:), kappa(:,:), dampl(:,:), dampr(:,:), dampt(:,:), &
        dampb(:,:), vxfold(:,:), vzfold(:,:), lambda(:,:), dvxdx_mem(:,:),    &
        dvzdz_mem(:,:), dvxdz_mem(:,:), dvzdx_mem(:,:), dxidx_mem(:,:),       &
        dxidz_mem(:,:), dPfdx_mem(:,:), dPfdz_mem(:,:), dvxfdx_mem(:,:),      &
        dvzfdz_mem(:,:), dtxxdx_mem(:,:), dtzzdz_mem(:,:), dtxzdx_mem(:,:),   &
        dtxzdz_mem(:,:), dtzzdx_mem(:,:), dtxxdz_mem(:,:), stf(:)

    ! Read from parameter file
    namelist /grid_params/ nx, nz, dx, dz, nt, dt
    namelist /bc_params/ npml, use_pml_l, use_pml_r, use_pml_t, use_pml_b, use_free_surf
    namelist /source_params/ sx, sz, f0, t0, amp, stftype, srctype
    namelist /receiver_params/ rec_loc_file
    namelist /save_params/ saveint, save_vx, save_vxf, save_vz, save_vzf, &
                           save_Pf, save_rec_dir, output_dir
    namelist /solver_params/ num_threads

    open(newunit=io, file='params.nml', status='old')
    read(io, nml=grid_params)
    read(io, nml=bc_params)
    read(io, nml=source_params)
    read(io, nml=receiver_params)
    read(io, nml=save_params)
    read(io, nml=solver_params)
    close(io)

    ! Wavefield save paths
    inquire(file=trim(output_dir), exist=exists)
    if (.not. exists) then
        call execute_command_line("mkdir -p "//trim(output_dir), exitstat=ios)
        if (ios /= 0) then
            print *, "Error creating directory: ", trim(output_dir)
            stop
        endif
    endif

    save_rec_dir = trim(output_dir)//"/"//trim(save_rec_dir)
    opth_vx  = trim(output_dir)//"/"//"vx"
    opth_vz  = trim(output_dir)//"/"//"vz"
    opth_vxf = trim(output_dir)//"/"//"vxf"
    opth_vzf = trim(output_dir)//"/"//"vzf"
    opth_Pf  = trim(output_dir)//"/"//"Pf"

    call read_receivers_from_file(rec_loc_file, xrec, zrec, nrec)

    ! Allocate and change indexing (0 index)
    allocate(ixrec(0:nrec-1))
    allocate(izrec(0:nrec-1))
    allocate(seis_vx(0:nrec-1,0:nt-1), source=0.0_rp)
    allocate(seis_vz(0:nrec-1,0:nt-1), source=0.0_rp)
    allocate(seis_vxf(0:nrec-1,0:nt-1), source=0.0_rp)
    allocate(seis_vzf(0:nrec-1,0:nt-1), source=0.0_rp)
    allocate(seis_pf(0:nrec-1,0:nt-1), source=0.0_rp)

    allocate(K(0:nz,0:nx), source=0.0_rp)
    allocate(a(0:nz,0:nx), source=0.0_rp)
    allocate(M(0:nz,0:nx), source=0.0_rp)
    allocate(mu(0:nz,0:nx), source=0.0_rp)
    allocate(vx(0:nz,0:nx), source=0.0_rp)
    allocate(vz(0:nz,0:nx), source=0.0_rp)
    allocate(Pf(0:nz,0:nx), source=0.0_rp)
    allocate(xi(0:nz,0:nx), source=0.0_rp)
    allocate(ax(0:nz,0:nx), source=0.0_rp)
    allocate(bx(0:nz,0:nx), source=0.0_rp)
    allocate(az(0:nz,0:nx), source=0.0_rp)
    allocate(bz(0:nz,0:nx), source=0.0_rp)
    allocate(rho(0:nz,0:nx), source=0.0_rp)
    allocate(eta(0:nz,0:nx), source=0.0_rp)
    allocate(vxf(0:nz,0:nx), source=0.0_rp)
    allocate(vzf(0:nz,0:nx), source=0.0_rp)
    allocate(txx(0:nz,0:nx), source=0.0_rp)
    allocate(tzz(0:nz,0:nx), source=0.0_rp)
    allocate(txz(0:nz,0:nx), source=0.0_rp)
    allocate(exx(0:nz,0:nx), source=0.0_rp)
    allocate(ezz(0:nz,0:nx), source=0.0_rp)
    allocate(exz(0:nz,0:nx), source=0.0_rp)
    allocate(phi0(0:nz,0:nx), source=0.0_rp)
    allocate(rhow(0:nz,0:nx), source=0.0_rp)
    allocate(rhof(0:nz,0:nx), source=0.0_rp)
    allocate(kappa(0:nz,0:nx), source=0.0_rp)
    allocate(dampl(0:nz,0:nx), source=0.0_rp)
    allocate(dampr(0:nz,0:nx), source=0.0_rp)
    allocate(dampt(0:nz,0:nx), source=0.0_rp)
    allocate(dampb(0:nz,0:nx), source=0.0_rp)
    allocate(vxfold(0:nz,0:nx), source=0.0_rp)
    allocate(vzfold(0:nz,0:nx), source=0.0_rp)
    allocate(lambda(0:nz,0:nx), source=0.0_rp)
    allocate(dvxdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dvzdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dvxdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dvzdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dxidx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dxidz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dPfdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dPfdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dvxfdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dvzfdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtxxdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtzzdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtxzdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtxzdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtzzdx_mem(0:nz,0:nx), source=0.0_rp)
    allocate(dtxxdz_mem(0:nz,0:nx), source=0.0_rp)
    allocate(stf(0:nt-1), source=0.0_rp)

    ! Load model parameters
    call read_binary_field("./model_parameters/lambda.bin", lambda)
    call read_binary_field("./model_parameters/lambda.bin", lambda)
    call read_binary_field("./model_parameters/mu.bin", mu)
    call read_binary_field("./model_parameters/rho.bin", rho)
    call read_binary_field("./model_parameters/rhof.bin", rhof)
    call read_binary_field("./model_parameters/rhow.bin", rhow)
    call read_binary_field("./model_parameters/a.bin", a)
    call read_binary_field("./model_parameters/M.bin", M)
    call read_binary_field("./model_parameters/phi.bin", phi0)
    call read_binary_field("./model_parameters/K.bin", K)

    ! Check stability
    call read_binary_scalar("./model_parameters/VF.bin", VF)
    call read_binary_scalar("./model_parameters/VS.bin", VS)
    cp = VF
    h = min(dx, dz)
    cfl = (dt/h)*cp
    print *,"Max velocity = ",cp
    print *,"cfl          = ",cfl
    if (cfl > 0.606) then
        print *, "Scheme is unstable (cfl = ',cfl,'), please increase dx or &
                  decrease dt."
        stop
    endif

    ! Find source index in grid
    distmin = 1e20
    !$omp parallel do
    do i=0,nz
        ztemp = i*dz
        do j=0,nx
            xtemp = j*dx 
            dist = sqrt((xtemp - sx)**2 + (ztemp - sz)**2)
            if (dist < distmin) then
                distmin = dist
                isz = i
                isx = j
            endif
        enddo
    enddo
    !$omp parallel do end

    ! Find receiver indices in grid
    !$omp parallel do
    do ir=0,nrec-1
        distmin = 1e20
        do i=0,nz
            ztemp = i*dz
            do j=0,nx
                xtemp = j*dx 
                dist = sqrt((xtemp - xrec(ir))**2 + (ztemp - zrec(ir))**2)
                if (dist < distmin) then
                    distmin = dist
                    izrec(ir) = i
                    ixrec(ir) = j
                endif
            enddo
        enddo
    enddo
    !$omp parallel do end

    ! Write output information for plotting later
    call save_plot_details(nt, dt, nx, nz, dx, dz, npml, sx, sz, &
                           nrec, xrec, zrec, output_dir)

    ! Initialize stf
    if (stftype == 0) then
        do it=0,nt-1
            t = it*dt
            stf(it) = amp * exp(-(f0**2)*(t-t0)**2) 
        enddo
    elseif (stftype == 1) then
        do it=0,nt-1
            t = it*dt
            stf(it) = (2*(PI*f0)**2 * (t-t0))*exp(-(PI*f0)**2*(t-t0)**2)
        enddo
    elseif (stftype == 2) then
        do it=0,nt-1
            t = it*dt
            stf(it) = (1 - 2*(PI*f0)**2*(t-t0)**2)*exp(-(PI*f0)**2*(t-t0)**2)
        enddo
    endif

    ! Write stf to file
    fmtspec = "(f10.6,f10.6)"
    opth_gen = trim(output_dir)//"/"//"stf.dat"
    open(newunit=io, file=opth_gen, action="write")
        do it=0,nt-1
            write(io,fmtspec) it*dt, stf(it)
        enddo
    close(io)

    ! Set up damping profile
    alphamax = PI*f0
    d0 = -(N+1)*cp*log(Rc) / (2*npml)
    ztot = nz*dz
    xtot = nx*dx

    !$omp parallel do
    do i=0,nz
        do j=0,nx
            ztemp = i*dz            
            xtemp = j*dx
            zpml = npml*dz
            xpml = npml*dx

            ! PML profile for top boundary
            if (use_pml_t .and. i < npml) then
                dampt(i,j) = d0*((zpml-ztemp)/zpml)**N

                alpha = (ztemp/zpml)*alphamax
                bz(i,j) = exp(-(dampt(i,j)/kappaz + alpha)*dt)
                az(i,j) = dampt(i,j)*(bz(i,j)-1)/(kappaz*(dampt(i,j)+kappaz*alpha))
            endif

            ! PML profile for bottom boundary
            if (use_pml_b .and. i > (nz-npml)) then
                dampb(i,j) = d0*((ztemp-ztot+zpml)/zpml)**N

                alpha = (1-(ztemp-ztot+zpml)/zpml)*alphamax
                bz(i,j) = exp(-(dampb(i,j)/kappaz + alpha)*dt)
                az(i,j) = dampb(i,j)*(bz(i,j)-1)/(kappaz*(dampb(i,j)+kappaz*alpha))
            endif

            ! PML profile for left boundary
            if (use_pml_l .and. j < npml) then
                dampl(i,j) = d0*((xpml-xtemp)/xpml)**N

                alpha = (xtemp/xpml)*alphamax
                bx(i,j) = exp(-(dampl(i,j)/kappax + alpha)*dt)
                ax(i,j) = dampl(i,j)*(bx(i,j)-1)/(kappax*(dampl(i,j)+kappax*alpha))
            endif

            ! PML profile for right boundary
            if (use_pml_r .and. j > (nx-npml)) then
                dampr(i,j) = d0*((xtemp-xtot+xpml)/xpml)**N

                alpha = (1-(xtemp-xtot+xpml)/xpml)*alphamax
                bx(i,j) = exp(-(dampr(i,j)/kappax + alpha)*dt)
                ax(i,j) = dampr(i,j)*(bx(i,j)-1)/(kappax*(dampr(i,j)+kappax*alpha))
            endif

        enddo
    enddo
    !$omp parallel do end


    ! Time loop
    do it=0,nt-1

        ! Txx, Tzz update
        !$omp parallel do
        do i=2,nz-1
            do j=1,nx-2

                ! Interpolated material parameters
                muav     = 0.25*(mu(i-1,j) + mu(i-1,j+1) + mu(i,j) + mu(i,j+1))
                lambdaav = 0.5*(lambda(i,j) + lambda(i,j+1))
                l2mu     = lambdaav + 2*muav
                aav      = 0.5*(a(i,j) + a(i,j+1))
                Mav      = 0.5*(M(i,j) + M(i,j+1))

                axav = 0.5*(ax(i,j) + ax(i,j+1))
                azav = 0.5*(az(i,j) + az(i,j+1))
                bxav = 0.5*(bx(i,j) + bx(i,j+1))
                bzav = 0.5*(bz(i,j) + bz(i,j+1))

                ! Solid velocity derivatives
                dvxdx = (vx(i,j-1) - 27*vx(i,j) + 27*vx(i,j+1) - vx(i,j+2)) / (24*dx)
                dvzdz = (vz(i-2,j) - 27*vz(i-1,j) + 27*vz(i,j) - vz(i+1,j)) / (24*dz)

                ! Fluid velocity derivatives
                dvxfdx = (vxf(i,j-1) - 27*vxf(i,j) + 27*vxf(i,j+1) - vxf(i,j+2)) / (24*dx)
                dvzfdz = (vzf(i-2,j) - 27*vzf(i-1,j) + 27*vzf(i,j) - vzf(i+1,j)) / (24*dz)

                ! Memory variables for PML
                dvxdx_mem(i,j)  = bxav*dvxdx_mem(i,j) + axav*dvxdx
                dvzdz_mem(i,j)  = bzav*dvzdz_mem(i,j) + azav*dvzdz
                dvxfdx_mem(i,j) = bxav*dvxfdx_mem(i,j) + axav*dvxfdx
                dvzfdz_mem(i,j) = bzav*dvzfdz_mem(i,j) + azav*dvzfdz

                ! Normal solid strain updates
                exx(i,j) = exx(i,j) + dt*((1/kappax)*dvxdx + dvxdx_mem(i,j))
                ezz(i,j) = ezz(i,j) + dt*((1/kappaz)*dvzdz + dvzdz_mem(i,j))

                ! Fluid strain update
                xi(i,j) = xi(i,j) - dt*((1/kappax)*dvxfdx + dvxfdx_mem(i,j)  &
                                      + (1/kappaz)*dvzfdz + dvzfdz_mem(i,j))

                ! Store solid and fluid stresses
                Pf(i,j)  = -aav*Mav*(exx(i,j) + ezz(i,j)) + Mav*xi(i,j)
                txx(i,j) = l2mu*exx(i,j) + lambdaav*ezz(i,j) - aav*Pf(i,j)
                tzz(i,j) = l2mu*ezz(i,j) + lambdaav*exx(i,j) - aav*Pf(i,j)

            enddo
        enddo
        !$omp parallel do end

        ! Txz update
        !$omp parallel do
        do i=1,nz-2
            do j=2,nx-1

                ! Material parameters
                muav = mu(i,j)

                axav = 0.5*(ax(i,j) + ax(i+1,j))
                azav = 0.5*(az(i,j) + az(i+1,j))
                bxav = 0.5*(bx(i,j) + bx(i+1,j))
                bzav = 0.5*(bz(i,j) + bz(i+1,j))

                ! Solid velocity derivatives
                dvxdz = (vx(i-1,j) - 27*vx(i,j) + 27*vx(i+1,j) - vx(i+2,j)) / (24*dz)
                dvzdx = (vz(i,j-2) - 27*vz(i,j-1) + 27*vz(i,j) - vz(i,j+1)) / (24*dx)

                ! Memory variables for PML
                dvxdz_mem(i,j) = bzav*dvxdz_mem(i,j) + azav*dvxdz
                dvzdx_mem(i,j) = bxav*dvzdx_mem(i,j) + axav*dvzdx

                ! Shear strain update
                exz(i,j) = exz(i,j) + (dt/2)*((1/kappaz)*dvxdz + dvxdz_mem(i,j)  &
                                            + (1/kappax)*dvzdx + dvzdx_mem(i,j))

                ! Store solid stress
                txz(i,j) = 2*muav*exz(i,j)

            enddo
        enddo
        !$omp parallel do end

        ! Add (stress/pressure) source
        if (srctype == 0) then
            ! Linearly partition between solid and fluid phases
            txx(isz,isx) = txx(isz,isx) + (1-phi0(isz,isx))*stf(it)
            tzz(isz,isx) = tzz(isz,isx) + (1-phi0(isz,isx))*stf(it)
            Pf(isz,isx)  = Pf(isz,isx) - phi0(isz,isx)*stf(it)
        end if

        ! Vx update
        !$omp parallel do
        do i=2,nz-1
            do j=2,nx-1

                ! Material parameters
                muav     = 0.5*(mu(i-1,j) + mu(i,j))
                lambdaav = lambda(i,j)
                l2mu     = lambdaav + 2*muav
                rhoav    = rho(i,j)
                rhofav   = rhof(i,j)
                rhowav   = rhow(i,j)
                aav      = a(i,j)
                Mav      = M(i,j)
                Kav      = K(i,j)

                axav = ax(i,j)
                azav = az(i,j)
                bxav = bx(i,j)
                bzav = bz(i,j)

                rhocoeff = rhowav*rhoav-rhofav**2
                vxfcoeff = dt / rhocoeff

                c0 = rhocoeff / dt
                c1 = c0 - (0.5*rhoav*Kav)

                ! Solid stress derivatives
                dtxxdx = (txx(i,j-2) - 27*txx(i,j-1) + 27*txx(i,j) - txx(i,j+1)) / (24*dx)
                dtxzdz = (txz(i-2,j) - 27*txz(i-1,j) + 27*txz(i,j) - txz(i+1,j)) / (24*dz)

                ! Fluid stress derivatives
                dPfdx = (Pf(i,j-2) - 27*Pf(i,j-1) + 27*Pf(i,j) - Pf(i,j+1)) / (24*dx)
                
                ! Memory variables for PML
                dtxxdx_mem(i,j) = bxav*dtxxdx_mem(i,j) + axav*dtxxdx
                dtxzdz_mem(i,j) = bzav*dtxzdz_mem(i,j) + azav*dtxzdz
                dPfdx_mem(i,j)  = bxav*dPfdx_mem(i,j) + axav*dPfdx

                ! Fluid velocity update
                vftemp = vxf(i,j)
                vxf(i,j) = (c1*vxf(i,j)                           &
                    -rhofav*((1/kappax)*dtxxdx + dtxxdx_mem(i,j)  &
                           + (1/kappaz)*dtxzdz + dtxzdz_mem(i,j)) &
                    - rhoav*((1/kappax)*dPfdx + dPfdx_mem(i,j))   &
                ) / c0

                ! Solid velocity update
                vftemp = 0.5*(vftemp + vxf(i,j))
                vx(i,j) = vx(i,j) + (                             &
                    rhowav*((1/kappax)*dtxxdx + dtxxdx_mem(i,j)   &
                           + (1/kappaz)*dtxzdz + dtxzdz_mem(i,j)) &
                    + rhofav*((1/kappax)*dPfdx + dPfdx_mem(i,j))  &
                    + rhofav*Kav*vftemp                           &
                ) / c0

            enddo
        enddo
        !$omp parallel do end

        ! Vz update
        !$omp parallel do
        do i=1,nz-2
            do j=1,nx-2

                ! Interpolated material parameters
                muav     = 0.5*(mu(i,j) + mu(i,j+1))
                lambdaav = 0.25*(lambda(i,j) + lambda(i,j+1) + lambda(i+1,j) + lambda(i+1,j+1))
                rhoav    = 0.25*(rho(i,j) + rho(i,j+1) + rho(i+1,j) + rho(i+1,j+1))
                rhofav   = 0.25*(rhof(i,j) + rhof(i,j+1) + rhof(i+1,j) + rhof(i+1,j+1))
                rhowav   = 0.25*(rhow(i,j) + rhow(i,j+1) + rhow(i+1,j) + rhow(i+1,j+1))
                Kav      = 0.25*(K(i,j) + K(i,j+1) + K(i+1,j) + K(i+1,j+1))
                Mav      = 0.25*(M(i,j) + M(i,j+1) + M(i+1,j) + M(i+1,j+1))
                aav      = 0.25*(a(i,j) + a(i,j+1) + a(i+1,j) + a(i+1,j+1))

                axav = 0.25*(ax(i,j) + ax(i,j+1) + ax(i+1,j) + ax(i+1,j+1))
                azav = 0.25*(az(i,j) + az(i,j+1) + az(i+1,j) + az(i+1,j+1))
                bxav = 0.25*(bx(i,j) + bx(i,j+1) + bx(i+1,j) + bx(i+1,j+1))
                bzav = 0.25*(bz(i,j) + bz(i,j+1) + bz(i+1,j) + bz(i+1,j+1))

                rhocoeff = rhowav*rhoav-rhofav**2
                vzfcoeff = dt / rhocoeff

                c0 = rhocoeff / dt
                c1 = c0 - (0.5*rhoav*Kav)

                ! Solid stress derivatives
                dtzzdz = (tzz(i-1,j) - 27*tzz(i,j) + 27*tzz(i+1,j) - tzz(i+2,j)) / (24*dz)
                dtxzdx = (txz(i,j-1) - 27*txz(i,j) + 27*txz(i,j+1) - txz(i,j+2)) / (24*dx)

                ! Fluid stress derivatives
                dPfdz = (Pf(i-1,j) - 27*Pf(i,j) + 27*Pf(i+1,j) - Pf(i+2,j)) / (24*dz)
                
                ! Memory variables for PML
                dtxzdx_mem(i,j) = bxav*dtxzdx_mem(i,j) + axav*dtxzdx
                dtzzdz_mem(i,j) = bzav*dtzzdz_mem(i,j) + azav*dtzzdz
                dPfdz_mem(i,j)  = bzav*dPfdz_mem(i,j) + azav*dPfdz

                ! Fluid velocity update
                vftemp = vzf(i,j)
                vzf(i,j) = (c1*vzf(i,j)                           &
                    -rhofav*((1/kappax)*dtxzdx + dtxzdx_mem(i,j)  &
                           + (1/kappaz)*dtzzdz + dtzzdz_mem(i,j)) &
                    - rhoav*((1/kappaz)*dPfdz + dPfdz_mem(i,j))   &
                ) / c0

                ! Solid velocity update
                vftemp = 0.5*(vftemp + vzf(i,j))
                vz(i,j) = vz(i,j) + (                             &
                    rhowav*((1/kappax)*dtxzdx + dtxzdx_mem(i,j)   &
                           + (1/kappaz)*dtzzdz + dtzzdz_mem(i,j)) &
                    + rhofav*((1/kappaz)*dPfdz + dPfdz_mem(i,j))  &
                    + rhofav*Kav*vftemp                           &
                ) / c0

            enddo
        enddo
        !$omp parallel do end

        ! Boundary conditions
        ! Free surface
        if (use_free_surf) then
            txz(0,:) = 0
            tzz(0,:) = 0
        else !  Dirichlet
            vz(0,:) = 0
            vzf(0,:) = 0
        endif

        ! Dirichlet
        vz(:,0)     = 0
        vz(:,nx+1)  = 0
        vz(nz+1:,:) = 0
        vzf(:,0)     = 0
        vzf(:,nx+1)  = 0
        vzf(nz+1:,:) = 0

        vx(:,0)     = 0
        vx(0,:)     = 0
        vx(:,nx+1:) = 0
        vx(nz+1:,:) = 0
        vxf(:,0)     = 0
        vxf(0,:)     = 0
        vxf(:,nx+1:) = 0
        vxf(nz+1:,:) = 0

        ! Save wavefield
        if (mod(it, saveint) == 0) then
            if (save_vx)  call save_field(vx, it, nz, nx, opth_vx, "vx")
            if (save_vz)  call save_field(vz, it, nz, nx, opth_vz, "vz")
            if (save_vxf) call save_field(vxf, it, nz, nx, opth_vxf, "vxf")
            if (save_vzf) call save_field(vzf, it, nz, nx, opth_vzf, "vxf")
            if (save_Pf)  call save_field(Pf, it,  nz, nx, opth_Pf, "Pf")
            call summarize_progress(it,nt,dt)
            print *,"Min/max amplitude: ",minval(vz),", ",maxval(vz)
        endif

        ! Save new seismograms (the correct way)
        do ir=0,nrec-1
            seis_pf(ir,it)  = Pf(izrec(ir),ixrec(ir))
            seis_vx(ir,it)  = vx(izrec(ir),ixrec(ir))
            seis_vz(ir,it)  = vz(izrec(ir),ixrec(ir))
            seis_vxf(ir,it) = vxf(izrec(ir),ixrec(ir))
            seis_vzf(ir,it) = vzf(izrec(ir),ixrec(ir))
        enddo

    ! End time loop
    enddo

    ! Write seismograms to file
    call save_seismograms(nt, dt, nrec, seis_pf, save_rec_dir, "Pff")
    call save_seismograms(nt, dt, nrec, seis_vx, save_rec_dir, "vxs")
    call save_seismograms(nt, dt, nrec, seis_vz, save_rec_dir, "vzs")
    call save_seismograms(nt, dt, nrec, seis_vxf, save_rec_dir, "vxf")
    call save_seismograms(nt, dt, nrec, seis_vzf, save_rec_dir, "vzf")

    contains

        ! Read receiver coordinates from file
        subroutine read_receivers_from_file(filename, xrec, zrec, nrec)
            implicit none
            character(len=*), intent(in) :: filename
            real(rp), allocatable, intent(out) :: xrec(:), zrec(:)
            integer, intent(out) :: nrec

            integer :: io, ios, i
            character(len=256) :: line

            ! First pass: count valid receiver lines
            nrec = 0
            open(newunit=io, file=filename, status='old', action='read', iostat=ios)
            if (ios /= 0) stop 'Error opening receiver file'
            
            do
                read(io, '(A)', iostat=ios) line
                if (ios /= 0) exit
                if (len_trim(line) == 0) cycle
                if (line(1:1) == "#") cycle
                nrec = nrec + 1
            enddo
            close(io)

            if (nrec == 0) stop 'No receivers found'

            allocate(xrec(0:nrec-1), zrec(0:nrec-1))

            ! Second pass: read receiver coordinates
            open(newunit=io, file=filename, status='old', action='read', iostat=ios)
            if (ios /= 0) stop 'Error opening receiver file for reading'

            i = 0
            do
                read(io, '(A)', iostat=ios) line
                if (ios /= 0) exit
                if (len_trim(line) == 0) cycle
                if (line(1:1) == "#") cycle
                read(line, *, iostat=ios) xrec(i), zrec(i)
                if (ios /= 0) stop 'Error reading receiver line'
                i = i + 1
            enddo
            close(io)
        end subroutine read_receivers_from_file

        ! Read a single scalar from file
        subroutine read_text_scalar(filename, value)
            implicit none
            character(len=*), intent(in) :: filename
            real(rp), intent(out) :: value
            integer :: io, ios

            open(newunit=io, file=filename, status='old', action='read', iostat=ios)
            if (ios /= 0) stop 'Error opening scalar file'

            read(io, *, iostat=ios) value
            if (ios /= 0) stop 'Error reading scalar'

            close(io)
        end subroutine read_text_scalar

        ! Read a single scalar from a binary file
        subroutine read_binary_scalar(filename, value)
            implicit none
            character(len=*), intent(in) :: filename
            real(rp), intent(out) :: value
            integer :: io, ios

            open(newunit=io, file=filename, form='unformatted', access='stream', &
                 action='read', status='old', iostat=ios)
            if (ios /= 0) stop 'Error opening binary scalar file'

            read(io, iostat=ios) value
            if (ios /= 0) stop 'Error reading binary scalar'

            close(io)
        end subroutine read_binary_scalar

        ! Read a 2D field from text file (array must be pre-allocated)
        subroutine read_text_field(filename, field)
            implicit none
            character(len=*), intent(in) :: filename
            real(rp), allocatable, intent(inout) :: field(:,:)
            integer :: io, ios

            if (.not. allocated(field)) stop 'Field not allocated'

            open(newunit=io, file=filename, status='old', action='read', iostat=ios)
            if (ios /= 0) stop 'Error opening field file'

            read(io, *, iostat=ios) field
            if (ios /= 0) stop 'Error reading field data'

            close(io)
        end subroutine read_text_field

        ! Read a 2D field from binary file (array must be pre-allocated)
        subroutine read_binary_field(filename, field)

            implicit none
            character(len=*), intent(in) :: filename
            real(rp), allocatable, intent(inout) :: field(:,:)
            integer :: io, ios, nbytes
            integer :: nx, nz

            if (.not. allocated(field)) stop 'Field not allocated'

            open(newunit=io, file=filename, form='unformatted', access='stream', &
                 action='read', status='old', iostat=ios)
            if (ios /= 0) stop 'Error opening field file'

            read(io) field
            close(io)

        end subroutine read_binary_field

        ! Save a 2D field to binary file
        subroutine save_field(field, it, nz, nx, output_dir, id)
            implicit none
            integer, intent(in) :: it, nz, nx
            real(rp), dimension(0:nz,0:nx), intent(in) :: field
            character(len=*), intent(in) :: id, output_dir
            character(100) :: filename, command
            integer :: status, io

            command = 'mkdir -p ' // output_dir
            call execute_command_line(command, exitstat=status)

            write(filename, "(A,'/',A,I0.5,A)") trim(output_dir), trim(id), it, ".dat"
            open(newunit=io, file=filename, status='replace', action='write', form='unformatted', iostat=status)
            if (status /= 0) stop 'Error opening file to save field'

            write(io) field
            close(io)
        end subroutine save_field

        ! Save seismograms to text files
        subroutine save_seismograms(nt, dt, nrec, seis, save_rec_dir, id)
            implicit none
            integer, intent(in) :: nt, nrec
            real(rp), intent(in) :: dt
            character(len=*), intent(in) :: save_rec_dir, id
            real(rp), intent(in) :: seis(0:nrec-1, 0:nt-1)
            integer :: ir, it, status
            character(256) :: filename, command
            integer :: io

            command = 'mkdir -p '//trim(save_rec_dir)
            call execute_command_line(command, exitstat=status)

            do ir=0,nrec-1
                write(filename, "(A,'/',A,'_file_',I3.3,'.dat')") trim(save_rec_dir), trim(id), ir
                open(newunit=io, file=filename, status='replace', action='write', iostat=status)
                if (status /= 0) stop 'Error opening seismogram file'

                do it=0,nt-1
                    write(io, '(F12.6,1X,F20.15)') dt*real(it,rp), seis(ir,it)
                enddo
                close(io)
            enddo

        end subroutine save_seismograms

        ! Print simulation progress
        subroutine summarize_progress(it, nt, dt)
            implicit none
            integer, intent(in) :: it, nt
            real(rp), intent(in) :: dt

            print *, ""
            print *, "Time step :", it, " out of ", nt
            print *, "Time (s)  :", it*dt, " out of ", nt*dt
        end subroutine summarize_progress

        ! Save plot details
        subroutine save_plot_details(nt, dt, nx, nz, dx, dz, npml, sx, sz, nrec, xrec, &
                                     zrec, save_dir)
            implicit none
            integer, intent(in) :: nt, nx, nz, npml, nrec
            real(rp), intent(in) :: dx, dz, dt, sx, sz
            real(rp), dimension(nrec), intent(in) :: xrec, zrec
            character(len=*), intent(in) :: save_dir
            character(256) :: save_path
            integer :: io, i

            save_path = trim(save_dir)//"/"//"plot_details.dat"

            open(newunit=io, file=save_path, status="replace", action="write")
            write(io,*) npml, 0
            write(io,*) nt, dt
            write(io,*) nx, nz
            write(io,*) dx, dz
            write(io,*) sx, sz
            write(io,*) nrec, 0
            do i = 1, nrec
                write(io,*) xrec(i), zrec(i)
            enddo
            close(io)
        end subroutine save_plot_details

end program poroelastic

import os

import numpy as np
import matplotlib.pyplot as plt


def biot_velocity(phi, rhos, rhof, a, lambdas, mu, ks, kf):
    """
    Compute fast/slow p-wave velocities and bulk density
    from poroelastic material parameters.
    """
    rho     = phi*rhof + (1-phi)*rhos
    rhow    = a*rhof/phi
    alpha   = 1 - (3*lambdas + 2*mu) / (3*ks)
    kk      = lambdas + 2*mu/3
    M       = ks / ((1 - kk/ks) - phi*(1 - ks/kf))

    # Derived Biot parameters
    P = ((1 - phi)*(1 - phi - kk/ks) + phi*kk/kf)*M + 4*mu/3
    Q = (1 - phi - kk/ks)*phi*M
    NN = mu
    R = (phi**2 * ks)/(1 - phi - kk/ks + phi*ks/kf)
    rho22 = a*phi*rhof
    rho12 = -phi*rhof*(a - 1)
    rho11 = (1 - phi)*rhos - rho12
    AA = rho11*rho22 - rho12**2
    BB = rho11*R + rho22*P - 2*rho12*Q
    CC = P*R - Q**2

    VF = np.sqrt((BB + np.sqrt(BB**2 - 4*AA*CC)) / (2*AA))
    VS = np.sqrt((BB - np.sqrt(BB**2 - 4*AA*CC)) / (2*AA))

    return VF, VS, rho


def main():
    # Grid dimension (add 1 to each dimension specified in params.nml)
    nx, nz = 301, 301
    show_plot = False

    # Example 2 layer
    two_layer = False

    # Material parameters
    phi = 0.3                          # Porosity
    kappa = 300e-15                    # Permebility
    rhos = 2500                        # Density of solid
    rhof = 1040                        # Density of fluid
    eta = 0.0                          # Fuid viscosity
    K = eta/kappa                      # Viscous damping
    a = 2.0                            # Toruosity
    mu = 4e9                           # Shear modulus
    ks = 20e9                          # Bulk modulus of solid
    kk = 10e9                          # Bulk modulus of dry frame
    kf = 2.5e9                         # Bulk modulus of fluid
    lambdas = kk - 2*mu/3              # 1st Lame parameter of solid
    rho = phi*rhof + (1-phi)*rhos      # Bulk density
    rhow = a*rhof/phi                  # Apparent density
    alpha = 1 - kk/ks                  # Biot parameter 1
    M = ks/((1-kk/ks) - phi*(1-ks/kf)) # Biot parameter 2

    # Compute fast and slow p-wave velocities
    VF, VS, _ = biot_velocity(phi, rhos, rhof, a, lambdas, mu, ks, kf)

    # Create grid of each material parameter
    V = np.ones([nz, nx], dtype=np.float32)
    phi *= V
    ks *= V
    lambdas *= V
    mu *= V
    M *= V
    alpha *= V
    rho *= V
    rhof = rhof*np.ones_like(V)
    rhos = (rho-phi*rhof)/(1-phi)
    rhow = a*rhof/phi
    K *= V

    # Make 2 layers
    if two_layer:
        # Material parameters
        phi2 = 0.15
        kappa2 = 100e-15
        rhos2 = 2600
        rhof2 = 1040
        eta2 = 0.0
        K2 = eta2/kappa2
        a2 = 1.5
        mu2 = 5e9
        ks2 = 20e9
        kk2 = 15e9
        kf2 = 2.5e9
        lambdas2 = kk2 - 2*mu2/3
        rho2 = phi2*rhof2 + (1-phi2)*rhos2
        rhow2 = a2*rhof2/phi2
        alpha2 = 1 - kk2/ks2
        M2 = ks2/((1-kk2/ks2) - phi2*(1-ks2/kf2))
        VF2, VS2, _ = biot_velocity(phi2, rhos2, rhof2, a2, lambdas2, mu2, ks2, kf2)

        # Create grid of each material parameter
        phi[100:, :] = phi2
        ks[100:, :] = ks2
        lambdas[100:, :] = lambdas2
        mu[100:, :] = mu2
        M[100:, :] = M2
        alpha[100:, :] = alpha2
        rho[100:, :] = rho2
        rhof[100:, :] = rhof2
        rhos[100:, :] = (rho2-phi2*rhof2)/(1-phi2)
        rhow[100:, :] = a2*rhof2/phi2
        K[100:, :] = K2

        if VF2 > VF:
            VF = VF2
            VS = VS2

    if not os.path.isdir("model_parameters"):
        os.mkdir("model_parameters")

    # Example of plotting porosity field
    if show_plot:
        fig, axs = plt.subplots(1, 1)
        im = axs.imshow(phi)
        fig.colorbar(im, label="Porosity")
        plt.show()

    # Save to binary file
    VF = np.array([VF])
    VS = np.array([VS])
    save_dir = "model_parameters"
    filedesc = ["phi", "lambda", "mu", "rho", "rhof", "rhow", "a", "M", "K",
                "VF", "VS"]
    props = [phi, lambdas, mu, rho, rhof, rhow, alpha, M, K, VF, VS]
    for i in range(len(props)):
        props[i] = props[i].astype(np.float32)
        # transpose to store column major
        props[i].T.tofile(os.path.join(save_dir, f"{filedesc[i]}.bin"))


if __name__ == "__main__":
    main()

# Poroelastic Modeling Code Documentation

### NOTE
The ```Makefile``` assumes you are using ```gfortran```. This can be changed by changing ```FC := gfortran``` to ```FC := your_compiler```. Compiler flags may need to be changed as well. I have only tested using ```gfortran```.

All Python scripts require numpy and matplotlib installed (e.g. ```pip install numpy matplotlib```). For more information on Python, see https://www.python.org/.

## Installation
Assuming you have downloaded the poroelastic.zip file to the directory
```~/Documents/Poroelastic``` you can then run the following commands:
```console
user@comp:~/Documents/Poroelastic$ unzip poroelastic.zip
user@comp:~/Documents/Poroelastic$ make
user@comp:~/Documents/Poroelastic$ tree
.
├── make_fields.py
├── Makefile
├── make_movie.py
├── params.nml
├── plot_receivers.py
├── poroelastic
├── poroelastic.f90
└── receiver_locs.dat

```
If you do not have ```tree``` installed you can simply run ```ls``` to list the files in the current working directory. Now the code is compiled and ready to run, however we must breifly discuss the input and output files first.

## Quick Start
If you want to run an example quickly and view wavefield movies or seismograms then run
```
user@comp:~/Documents/Poroelastic$ python make_fields.py
user@comp:~/Documents/Poroelastic$ ./poroelastic
```
and after the code is finished, run
```
user@comp:~/Documents/Poroelastic$ python make_movie OUTPUT/Pf
```
Use any video playing software of your choice to read/play ```OUTPUT/Pf_animation.mp4```.
to view seismograms run
```
user@comp:~/Documents/Poroelastic$ python plot_receivers.py OUTPUT/seis Pf 1000
```

## Input Files
The ```poroelastic``` program requires 11 input files that should be placed in the directory ```model_parameters/```. These are poroelastic model parameters and should be (N+1,M+1), where N and M are the number of grids in the z and x directions, sized matrices saved in column major binary files. The exceptions are the files ```VF.bin``` and ```VS.bin```, which are a single float that carries the largest fast and slow P-wave velocities for computing the CFL number to check the stability. An example of how to write these parameters using a Python scipt is given in ```make_fields.py``` and can be run with
```
user@comp:~/Documents/Poroelastic$ python make_fields.py
user@comp:~/Documents/Poroelastic$ tree
.
├── make_fields.py
├── Makefile
├── make_movie.py
├── model_parameters
│   ├── a.bin
│   ├── K.bin
│   ├── lambda.bin
│   ├── M.bin
│   ├── mu.bin
│   ├── phi.bin
│   ├── rho.bin
│   ├── rhof.bin
│   ├── rhow.bin
│   ├── VF.bin
│   └── VS.bin
├── params.nml
├── plot_receivers.py
├── poroelastic
├── poroelastic.f90
└── receiver_locs.dat

```
A description of each of these parameters can also be found in ```make_fields.py```, along with functions to compute the fast and slow P-wave velocities.

## Running the Code
### Input parameters
To see the input parameters open up ```params.nml``` with a text editor or ```cat``` the file:
```
user@comp:~/Documents/Poroelastic$ cat params.nml
&grid_params
    nx = 300
    nz = 300
    dx = 2.0
    dz = 2.0
    nt = 6000
    dt = 1.0e-4
/

&bc_params
    ! # PML layers
    npml = 15

    ! Turn on/off pml left (l), right (r), bottom (b), top (t)
    use_pml_l = .true.
    use_pml_r = .true.
    use_pml_t = .true.
    use_pml_b = .true.

    ! Use free surface boundary condition at surface (t)
    ! Requires use_pml_t = .false.
    use_free_surf = .false.
/

&source_params
    ! Explosion source x,z
    sx = 300.0
    sz = 300.0

    ! Source wavelet dominant frequency, time delay, and amplitude
    f0 = 30.0
    t0 = 0.067
    amp = 1.0

    ! Source time function (0=gaussian, 1=1st derivative of gaussian, 2=ricker)
    stftype = 1

    ! Unused
    srctype = 0
/

&receiver_params
    ! Path to receiver locations file
    rec_loc_file = "receiver_locs.dat"
/

&save_params
    ! Output directory
    output_dir = "OUTPUT"

    ! Save wavefield snapshot interval
    saveint = 50

    ! Receiver save directory
    save_rec_dir = "seis"

    ! Turn on/off save for wavefields
    ! vx, vz   : solid particle velocities
    ! vxf, vzf : fluid particle velocities
    ! Pf       : pore fluid pressure
    save_vx  = .flase.
    save_vxf = .flase.
    save_vz  = .true.
    save_vzf = .true.
    save_Pf  = .true.
/

&solver_params
    num_threads = 8
/

```
All of the necessary and optional parameters are self-explanatory and/or documented. The only 'quirk' is to make sure that nx and nz are set to 1 less than the size of the input models in ```model_parameters/```. Additionally, the PML is not added to the model, it is applied to the size of the model. So, make sure to account for the size of the PML when specifying source/receiver coordinates so as to not place them in the PML. For example, if you have a PML of size 10 and dx=2, then the first 20m of the model in the x direction will be PML. The source coordinates are defined in meters and the coordinate system is positive in the x and z (down) directions. Therefore, (0, 0) is defined to be the upper left side of the model. The ```num_thread``` parameter will set the number of threads for OpenMP to use.

The receiver coordinates are specified in the ```rec_loc_file``` which is a parameter in the ```receiver_params``` section of ```params.nml```. These coordinates are the same as the source and neex (x, z) specified in the format given in the example ```receiver_locs.dat``` file.

To run the code simply run
```
user@comp:~/Documents/Poroelastic$ ./poroelastic
```
and if no errors have occured, you will see the solver progress printed to the terminal. The first and last few steps should look like
```
 Max velocity =    2934.66675    
 cfl          =   0.146733329    
 
 Time step :           0  out of         6000
 Time (s)  :   0.00000000      out of   0.599999964    
 Min/max amplitude:   -1.10852804E-22 ,    1.10852804E-22
 
 Time step :          50  out of         6000
 Time (s)  :   4.99999989E-03  out of   0.599999964    
 Min/max amplitude:   -2.71759107E-20 ,    2.71759107E-20
 
 Time step :         100  out of         6000
 Time (s)  :   9.99999978E-03  out of   0.599999964    
 Min/max amplitude:   -4.58460967E-18 ,    4.58461008E-18

 ...

 Time step :        5850  out of         6000
 Time (s)  :  0.584999979      out of   0.599999964    
 Min/max amplitude:   -4.76189531E-12 ,    4.82348666E-12
 
 Time step :        5900  out of         6000
 Time (s)  :  0.589999974      out of   0.599999964    
 Min/max amplitude:   -4.59345929E-12 ,    4.65369453E-12
 
 Time step :        5950  out of         6000
 Time (s)  :  0.594999969      out of   0.599999964    
 Min/max amplitude:   -4.95084052E-12 ,    5.01253466E-12
```
After the code has successfully ran, we can look at the output files.

## Output Files
All output files are saved to the directory specified by ```output_dir``` in ```params.nml```. By default, this directory is ```OUTPUT/```. Running
```
user@comp:~/Documents/Poroelastic$ tree OUTPUT/
OUTPUT/
├── Pf
│   ├── Pf00000.dat
│   ├── Pf00050.dat
|   ...
│   ├── Pf05900.dat
│   └── Pf05950.dat
├── plot_details.dat
├── seis
│   ├── Pff_file_000.dat
│   ├── Pff_file_001.dat
|   ...
│   ├── vxf_file_000.dat
│   ├── vxf_file_001.dat
|   ...
│   ├── vxs_file_000.dat
│   ├── vxs_file_001.dat
|   ...
│   ├── vzf_file_000.dat
│   ├── vzf_file_001.dat
|   ...
│   ├── vzs_file_000.dat
│   ├── vzs_file_001.dat
|   ...
├── stf.dat
├── vz
│   ├── vz00000.dat
│   ├── vz00050.dat
|   ...
│   ├── vz05900.dat
│   └── vz05950.dat
└── vzf
    ├── vxf00000.dat
    ├── vxf00050.dat
    ...
    ├── vxf05900.dat
    └── vxf05950.dat
```
The ```save_rec_dir```, which by default is ```seis/```, contains the x and z component seismograms for the fluid and solid particle velocities as well as the pressure seismograms. Each record is named COM_file_REC.dat where COM is Pff, vxs, vxf, vzs, or vzf which correspond to pressure, horizontal component of solid velocity, horizontal component of fluid velocity, vertical component of solid velocity, and vertical component of fluid velocity, and REC is the receiver number. The receiver number starts at 0 and counts up to N-1, for N receivers specified the ```rec_loc_file```. Currently the naming convention stops at 999 receivers, but that can easily be changed in the string formatting section before the receivers are saved in ```poroelastic.f90```. The receivers are stored as text files where the first column is time and the second column is velocity or pressure.

The wavefields are saved in ```Pf/```, ```vx/```, ```vzf```, etc. and are, for example (50th step of pressure wavefield), saved as ```Pf/Pf00050.dat```. Currently the naming convention stops at 99999 steps, but that can easily be changed in the string formatting section before the wavefields are saved in ```poroelastic.f90```. The wavefields are all (nz+1, nx+1) binary files stored in column major format.

## Examples
Two examples can quickly be run with the ```make_fields.py``` code. If you run the code with not altering it, it will make a homogeneous model. You can also set ```two_layer = True``` and run ```python make_fields.py``` again to make a two layer model. Below I show two pressure wavefields and two pressure records. The left images are from the homogeneous model and the right images are from the two layer model.

### Wavefield Movies
The script ```make_movie.py``` can be run with ```python make_movie.py OUTPUT/Pf``` or any other path to where wavefields have been saved. This will output a ```OUTPUT/Pf_animation.mp4``` or other file with similar naming convention according to what wavefield is used.

<p align="center">
  <img src="images/pressure_wavefield.png" alt="Image 1" width="45%" />
  <img src="images/pressure_wavefield_2layer.png" alt="Image 2" width="45%" />
</p>

### Plotting Seismograms
The script ```plot_receivers.py``` can be run with ```python plot_receivers.py OUTPUT/seis Pf 1000```, where the first parameter is the path to where the seismograms are saved, the second parameter is Pf, vxs, vxf, vzs, or vzf to specify the component to plot, and the last just scales the waveform.

<p align="center">
  <img src="images/pressure_records.png" alt="Image 1" width="45%" />
  <img src="images/pressure_records_2layer.png" alt="Image 2" width="43%" />
</p>

## Contact
joemcnease11@gmail.com
jmcnease@uh.edu

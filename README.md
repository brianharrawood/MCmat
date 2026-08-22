MCmat - MCcat material file generator
=====================================

This is a replacement for the penelope programs material.f and
MC-GPU_create_materials.f.  It is the original fortran code with some
tweaking so that there is no interaction with the user at runtime. It
generates material files compatible with MC-GPU (and MCcat).

New features include:
1. All parameters are passed in from the command line.
2. Both commands (material and MC-GPU_create_material) are combined into one executable.
3. The penelope data files can be in any directory (specified with an ENV var)

These new features are gained through the loss of some
flexibility. Materials may no longer be specified by reading them from
the file pdcompos.p06. Atomic numbers and weight fractions are used
instead. The EMIN and EMAX are coded as 500 and 145000 respectively
and the number of bins used for the energies is fixed at 125.

Build and Test
--------------

Like other code in the CTkit, this project is designed for a Linux
system.

THis is a FORTRAN program which requires the gfortran compiler.

To assure you have the dependencies installed:

    % sudo apt update -y
    % sudo apt install gfortran -y

To build, start in the project root:

    % mkdir BUILD; cd BUILD
    % cmake ../source
    % make
    % make install
    % make test
    

Usage
-----

The command line should be 'like':

`MCmat air, 6, 0.000134, 7, 0.755268, 8, 0.231781, 17, 0.012817, 0.001205, ./`

Generally, label, z1, %z1, z2, %z2, ... zn, %zn, density, output_path

Where:
label is an identifying string,
z? is an atomic number,
%z? is the fracional weight, <use any number of these pairs>
density is the material density (g/cm*3),
and output files named 'label'.mat and 'label'.mcmat are written in the
output_path directory

To locate the penelope_data files (*.p06, etc) two shell variables are
available: `PENDATA_DIR` and `DS2_ROOT` If `PENDATA_DIR` is set it is
used as the path to the data directory. If it is not set, the program
check for `DS2_ROOT`. If it exists, the path is set to
`DS2_ROOT`/penelope_data. If neither are set, the path defaults to
`./penelope_data`.

Project history
---------------

This started as a rewrite of these programs in C++ (MatCat). The first
attempt is saved in the obsolete dir (source/obs). The program just
needed a new 'front-end' to implement the features listed
above. Writing it in Fortran has proved to be the quickest way to
accomplish this.

Acknowledgements
----------------

This is program represents a small modification to fortran programs
originally developed for the PENELOPE software system and later
adopted by the MC-GPU project.

https://github.com/DIDSR/MCGPU
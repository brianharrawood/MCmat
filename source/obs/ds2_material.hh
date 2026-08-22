#ifndef _DS2_MAT_
#define _DS2_MAT_

/*
  This is a translation of fortran to C++ of:
  penelope.f
  material.f and
  MC-GPU_create_material_data.f
  
  CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
  C                                                                      C
  C    PPPPP   EEEEEE  N    N  EEEEEE  L        OOOO   PPPPP   EEEEEE    C
  C    P    P  E       NN   N  E       L       O    O  P    P  E         C
  C    P    P  E       N N  N  E       L       O    O  P    P  E         C
  C    PPPPP   EEEE    N  N N  EEEE    L       O    O  PPPPP   EEEE      C
  C    P       E       N   NN  E       L       O    O  P       E         C
  C    P       EEEEEE  N    N  EEEEEE  LLLLLL   OOOO   P       EEEEEE    C
  C                                                                      C
  C                                                   (version 2006).    C
  C                                                                      C
  C  Subroutine package for Monte Carlo simulation of coupled electron-  C
  C  photon transport in homogeneous media.                              C
  C                                                                      C
  CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
  C
  CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
  C                                                                      C
  C  PENELOPE/PENGEOM (version 2006)                                     C
  C  Copyright (c) 2001-2006                                             C
  C  Universitat de Barcelona                                            C
  C                                                                      C
  C  Permission to use, copy, modify, distribute and sell this software  C
  C  and its documentation for any purpose is hereby granted without     C
  C  fee, provided that the above copyright notice appears in all        C
  C  copies and that both that copyright notice and this permission      C
  C  notice appear in all supporting documentation. The Universitat de   C
  C  Barcelona makes no representations about the suitability of this    C
  C  software for any purpose. It is provided "as is" without express    C
  C  or implied warranty.                                                C
  C                                                                      C
  CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
*/

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>

#include <stdlib.h>
#include <math.h>
#include <dirent.h>
#include <errno.h>

#include "FileIO.hh"
#include "ds2_data.hh"

#define ds2_materal_VERSION 0.99

// fortran naming preserved where possible

// Compton scattering
struct Compton_t {
  // fortran naming!
  double FC;
  double UIC;
  double FJ0C;
  int    KZC;
  int    KSC;
};

// Oscillator table (analogous to ICRU37).
struct Oscillator_t {
  double FF;
  double UUI;
  double WWRI;
  double FFJ0;
  int    KKZ;
  int    KKS;
};

// E/P inelastic collisions
struct Inelastic_t {
  // fortran naming!
  double F;
  double UI;
  double WRI;
  int    KZ;
  int    KS;
};

// Ground State Configurations (pdatconf.p06)
struct GroundState_t {
  int         IZZ; // IIZ atomic number (z)
  int         IS;  // IS  code number of shell
  std::string CH5; // CH5 e.g.: 1s1/2  - unused
  int         IFI; // IFI (or IIF) Shell occupation number (f_i).
  int         IE;  // IE  Ionization energy (eV).
  double      CCP; // CCP One-electron Compton profile at P_z=0.
};

struct AtomicSpec_t {
  int    theZ;
  double FBW; // weight fraction per element
  double ATW; // atomic weight
  double STF; // FBW/ATW
  // ground state data
  std::vector<GroundState_t> ground_states;
};

struct Material_t {
  std::string name;
  std::vector<AtomicSpec_t> elements;
  double RHO;  // mass density
  double VMOL; // molecules/volume
  double ZT;  
  double AT;
  double EXPOT;
  std::vector<Inelastic_t> ie_collision;
  int    NOSCCO;
  std::vector<Compton_t> compton_vector;
};

int  mk_material_definition(std::vector<Material_t> &materials, std::string data_dir, std::string output_path);
int  get_grnd_state_data(std::string data_dir,  std::vector<AtomicSpec_t> &_atomic_specs);
int  mk_oscillator_table(Material_t &this_material);
int  write_file(Material_t material, std::string output_path);

int  test_input(const char *name, Material_t new_material, std::vector<int> Z_test);
int  polish_material(const char *name, Material_t &new_material);
int  get_PENMAT_dir(std::string &the_PenMat_directory);
void usage(const char * name);

#endif

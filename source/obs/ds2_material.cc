#include "ds2_material.hh"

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

// expects command line like
// air, 6, 0.000134, 7, 0.755268, 8, 0.231781, 17, 0.012817,   0.001205, air.mat
// label, z1, %z1, z2, %z2, ... zn, %zn, density, output_name

// uses ENV variables to find penelope data directory
// 1st looks for DS2_PENMAT
// 2nd looks for DS2_ROOT (and uses DS2_root/penelope_data)
// 3rd looks for local folder ./penelope_data

int main(int argc, char * argv[])
{
  // this is a vector - but currently this only does one material at a
  // time because it only reads params from command line!
  std::vector<Material_t> materials;

  Material_t new_material;

  // jus checks for duplications
  std::vector<int> Z_test;  
  
  // test input
  if(argc < 2){
    std::cerr << "Error - insufficient arguments" << std::endl;
    usage(argv[0]);
    exit(EXIT_FAILURE);
  }
  
  new_material.name = argv[1];
  
  int count = argc - 2;

  // read command line
  // pairs of Z and weight fractions
  int i = 2;
  while (count > 2){
    AtomicSpec_t input;
    input.theZ = std::stoi(argv[i++]);

    // just for testing dups
    Z_test.push_back(input.theZ);
    
    // weight fraction per element
    input.FBW  = std::stof(argv[i++]); 

    new_material.elements.push_back(input);
    
    count -= 2;
  }

  // overall material density
  new_material.RHO = std::stof(argv[i++]);

  // output file name
  std::string output_path = argv[i];

  // error check
  if(0 != test_input(argv[0], new_material, Z_test)){
    exit(EXIT_FAILURE);
  }    
  
  // groom element data 
  if(0 != polish_material(argv[0], new_material)) {
    exit(EXIT_FAILURE);
  }    
  
  // finished loading params
  materials.push_back(new_material);

  // get path to penelope data files (*.p06)
  // currently only need one file -> pdataconf.p06
  std::string the_PenMat_directory;

  // check the ENV
  if(0 != get_PENMAT_dir(the_PenMat_directory)){
    exit(EXIT_FAILURE);
  }
  
  // generate material definition (fortran function PEMATW)
  if(0 != mk_material_definition(materials, the_PenMat_directory, output_path)){
    exit(EXIT_FAILURE);
  }
  
  return(0);
}

// loop over elemental specs to build composite material
int mk_material_definition(std::vector<Material_t> &materials, std::string the_PenMat_directory, std::string output_path)
{
  auto material_itr = materials.begin();
  
  for(; material_itr != materials.end(); material_itr++){
    
    // pdataconf.p06
    if (0 != get_grnd_state_data(the_PenMat_directory, material_itr->elements)){
      return(-1);
    }
    
    if (0 != mk_oscillator_table(*material_itr)){
      return(-1);
    }

    // write file
    if(0 != write_file(*material_itr, output_path)){
      return(-1);;
    }
  
  }
  
  return(0);
}

// gets ground state data from the /pdatconf.p06 file and attaches it
// to the atom_specs
int get_grnd_state_data(std::string data_dir, std::vector<AtomicSpec_t> &atomic_specs)
{
  FileIO filer;
  char * el_buffer = 0;
  size_t file_size;
  
  std::string conf_file = data_dir + "/pdatconf.p06";

  try {
    file_size = filer.read_txt_file(conf_file, &el_buffer);
  }
  catch(Exception_t e){
    std::cerr << e.message;
    return(-1);
  }

  std::vector<std::string> lines_in_file;
  filer.buffer_to_lines(el_buffer, file_size, lines_in_file);

  int line_count = 1;
  // parse file
  for (auto line : lines_in_file){

    if(line[0] == 'C'){
      // fortran comments used in data file
      line_count++;
      continue;
    }

    std::stringstream sstream(line);

    //sstream >> std::ws;  // eat up any leading white spaces
    
    if(sstream.peek() == '\n'){
      line_count++;
      continue;
    }
       
    // scan line into new_state
    GroundState_t new_state;
    sstream >>  
      new_state.IZZ >>
      new_state.IS >> 
      new_state.CH5 >>
      new_state.IFI >>
      new_state.IE >>
      new_state.CCP;

    if(sstream.fail()){
      std::cerr << "Corrupt data at line " << line_count << " of file " << conf_file << std::endl;
      return(-1);
    }

    line_count++;

    auto atomic_specs_itr = atomic_specs.begin();

    for(; atomic_specs_itr != atomic_specs.end(); atomic_specs_itr++){

      if(atomic_specs_itr->theZ == new_state.IZZ){
	atomic_specs_itr->ground_states.push_back(new_state);
	break;
      }
    }
    
  }
  
  delete[] el_buffer;
  
  return(0);
}

int mk_oscillator_table(Material_t &this_material)
{
  double FT = 0.0;
  std::vector<Oscillator_t> oscillator_vector;
  std::vector<Compton_t> compton_vector = this_material.compton_vector;
  
  // The 1st oscillator corresponds to the conduction band, which is
  // tentatively assumed to consist of outer shells with binding
  // energies less than 13 eV.
  Oscillator_t new_oscillator;
  new_oscillator.FF   = 0.0;
  new_oscillator.UUI  = 0.0;
  new_oscillator.WWRI = 0.0;
  new_oscillator.FFJ0 = 0.0;
  new_oscillator.KKZ  = 0;
  new_oscillator.KKS  = 0;
  oscillator_vector.push_back(new_oscillator);

   std::vector<AtomicSpec_t> &atomic_specs = this_material.elements;
   
  // remaining oscillators based on elements properties
  auto atomic_specs_itr = atomic_specs.begin();
  
  for(; atomic_specs_itr != atomic_specs.end(); atomic_specs_itr++){

    std::vector<GroundState_t> z_gnd_state = atomic_specs_itr->ground_states;
    auto z_gnd_state_itr = z_gnd_state.begin();
    
    for(; z_gnd_state_itr != z_gnd_state.end(); z_gnd_state_itr++){
      
      if(z_gnd_state_itr->IFI > 0){
	
	new_oscillator.FF  = z_gnd_state_itr->IFI * atomic_specs_itr->STF;
	new_oscillator.UUI = z_gnd_state_itr->IE;
	new_oscillator.FFJ0 = z_gnd_state_itr->CCP;
	new_oscillator.KKZ = z_gnd_state_itr->IZZ;

	if((new_oscillator.KKZ > 6) && (z_gnd_state_itr->IS < 10))
	  new_oscillator.KKS = z_gnd_state_itr->IS;
	else 
	  new_oscillator.KKS = 30;

	FT = FT + new_oscillator.FF;
	if(z_gnd_state_itr->IE < 13.0){
	  // this changes first oscillator
	  Oscillator_t &FirstOscillator = oscillator_vector[0];
	  FirstOscillator.FF = FirstOscillator.FF + z_gnd_state_itr->IFI * atomic_specs_itr->STF;
	}
	
	oscillator_vector.push_back(new_oscillator);
      }
    }
  }

  if(abs(FT - this_material.ZT) > ( this_material.ZT * 1e-10)){
    std::cerr << " STOP. Unbalanced charges (compound)." << std::endl;
    return(-1);
  }
  
  // sort oscillators by increasing energy
  std::sort(oscillator_vector.begin(), oscillator_vector.end(),
	    [](Oscillator_t a, Oscillator_t b)
	    {
	      return a.UUI < b.UUI;
	    });
  
  // ************  Plasma energy and conduction band excitations.

  double AOB = 5.291772108e-9; // Bohr radius (cm)
  double HREV = 27.2113845e0;   // Hartree energy (eV)
    
  double OP2   = (4 * M_PI) * this_material.VMOL * pow(AOB, 3) * pow(HREV,2);
  double OMEGA = sqrt(OP2);
  double EP = OMEGA * sqrt(oscillator_vector[0].FF/this_material.ZT);
  double FP = oscillator_vector[0].FF;

  if(FP > this_material.ZT + 1.0e-13){
    std::cerr << "FP is too large." << std::endl;
    return(-1);
  }

  int i;
  int IFCB;
  int NOS =  oscillator_vector.size();
  
  if((EP < 1.0) || FP < 0.5){
    //****  Insulator. There is no conduction band.
    IFCB = 0;

    // starts at first oscillator
    for(i = 0; i < NOS-1; i++){
      oscillator_vector[i].FF   = oscillator_vector[i+1].FF;
      oscillator_vector[i].UUI  = oscillator_vector[i+1].UUI;
      oscillator_vector[i].FFJ0 = oscillator_vector[i+1].FFJ0;
      oscillator_vector[i].KKZ  = oscillator_vector[i+1].KKZ;
      oscillator_vector[i].KKS  = oscillator_vector[i+1].KKS;
    }

    NOS = NOS - 1;
    
  } else {
    //****  Conductor. Outer shells are 'moved' to the c.b.
    double FPP = FP;
    int    IDEAD = 0;
    IFCB = 1;
    
    i = 1;    
    // starts at second oscillator
    while((oscillator_vector[i].FF < FPP) && (i < NOS)){
      FPP = FPP - oscillator_vector[i].FF;
      oscillator_vector[i].FF = 0.0;
      IDEAD++;
      i++;
    }
    if(i < NOS){
      oscillator_vector[i].FF -= FPP;
      if(fabs(oscillator_vector[i].FF) < 1e-12){
	FP += oscillator_vector[i].FF;
	oscillator_vector[i].FF = 0.0;
	IDEAD++;
      }
    }
    oscillator_vector[0].FF   = FP;
    oscillator_vector[0].UUI  = 0.0;
    oscillator_vector[0].WWRI = EP;
    oscillator_vector[0].FFJ0 = 0.75 / sqrt(3 * pow(M_PI, 2) * this_material.VMOL * pow(AOB, 3) * FP);
    oscillator_vector[0].KKZ  = 0;
    oscillator_vector[0].KKS  = 30;

    if(IDEAD > 0){
      for(i = 1; i < (NOS - IDEAD); i++){
	oscillator_vector[i].FF   = oscillator_vector[i+IDEAD].FF;
	oscillator_vector[i].UUI  = oscillator_vector[i+IDEAD].UUI;
	oscillator_vector[i].FFJ0 = oscillator_vector[i+IDEAD].FFJ0;
	oscillator_vector[i].KKZ  = oscillator_vector[i+IDEAD].KKZ;
	oscillator_vector[i].KKS  = oscillator_vector[i+IDEAD].KKS;
      }
      //
      NOS = NOS - IDEAD;
    }
  }

  //****  Check f-sum rule.
  double SUM = 0;
  for(i = 0; i < NOS; i++){
    SUM += oscillator_vector[i].FF;
  }

  if(fabs(SUM - this_material.ZT) > (this_material.ZT * 1e-12)){
    double FACT = this_material.ZT / SUM;
    for(int j = 0; j < NOS; i++){
      oscillator_vector[j].FF *= FACT;
    }
  }

  //
  //****  Initial parameters for Compton scattering (before grouping).
  //
  int NOSTC = NOS;
  double CSUMT = 0.0;

  for(i = 0; i < NOSTC; i++){
    Compton_t new_compton;
    new_compton.FC   = oscillator_vector[i].FF;
    new_compton.UIC  = oscillator_vector[i].UUI;
    new_compton.FJ0C = oscillator_vector[i].FFJ0;
    new_compton.KZC  = oscillator_vector[i].KKZ;
    new_compton.KSC  = oscillator_vector[i].KKS;
    compton_vector.push_back(new_compton);

    CSUMT += new_compton.FC * new_compton.FJ0C;
  }    

  //
  //************  Sternheimer's adjustment factor.
  //
  double TST, AAL, AAU, AA;

  if (NOS > 1) {
    TST = this_material.ZT * log(this_material.EXPOT);
    AAL = 0.5;
    AAU = 10.0;
    
    do {
      AA = 0.5 * (AAL + AAU);
      SUM = 0.0;
      
      for (int I = 1; I <= NOS; ++I) {
	if (I == 1 && IFCB == 1) {
	  SUM += oscillator_vector[0].FF * log(oscillator_vector[0].WWRI);
	} else {
	  double WI2 = pow(AA * oscillator_vector[I-1].UUI, 2) +
	    0.666666666666666 * (oscillator_vector[I-1].FF / this_material.ZT) * pow(OMEGA, 2);
	 oscillator_vector[I-1].WWRI = sqrt(WI2);
	  SUM += oscillator_vector[I-1].FF * log(oscillator_vector[I-1].WWRI);
	}
      }
      
      if (SUM < TST) {
	AAL = AA;
      } else {
	AAU = AA;
      }
    } while (AAU - AAL > 1.0e-14 * AA);

  } else {
    oscillator_vector[0].UUI = fabs(oscillator_vector[0].UUI);
    oscillator_vector[0].WWRI = exp(this_material.EXPOT);
  }

  //std::cout << "Sternheimer adjustment factor = " << AA << std::endl;

  // verification
  double EXPT= oscillator_vector[0].FF * log(oscillator_vector[0].WWRI);
  TST =  oscillator_vector[0].FF;
  
  if(NOS > 1) {
    for(int i = 1; i < NOS; i++){
      EXPT += oscillator_vector[i].FF * log(oscillator_vector[i].WWRI);
      TST +=  oscillator_vector[i].FF;
    }
  }
  
  if(fabs(TST - this_material.ZT) > (1.0 - (8 * this_material.ZT))){
    std::cerr <<  "STOP. Inconsistent oscillator strength data" << std::endl;
    std::cerr <<  "TST -  this_material.ZT = " << TST -  this_material.ZT << std::endl;
    return(-1);
  }
  
  EXPT = exp(EXPT/this_material.ZT);
  if(fabs(EXPT - this_material.EXPOT) > (1.0 - (8 * this_material.EXPOT))){
    std::cerr <<  "EXPT-this_material.EXPOT = " << EXPT-this_material.EXPOT << std::endl;
    std::cerr << "Number of oscillators = " << NOS << std::endl;
    for(int i = 0; i < NOS; i++){
      std::cerr << oscillator_vector[i].FF << " ";
      std::cerr << oscillator_vector[i].UUI << " ";
      std::cerr << oscillator_vector[i].WWRI << " ";
      std::cerr << oscillator_vector[i].FFJ0 << " ";
      std::cerr << oscillator_vector[i].KKZ << " ";
      std::cerr << oscillator_vector[i].KKS << std::endl;
    }
    std::cerr << "STOP. Inconsistent oscillator strength data (2)." << std::endl;
    return(-1);
  }
  
  //****  Oscillators with resonance energies differing by a factor less
  //      than RGROUP are grouped as a single oscillator.

  std::vector<Oscillator_t> test_oscillators(oscillator_vector);

  // sort oscillators by increasing energy
  std::sort(test_oscillators.begin(), test_oscillators.end(),
	    [](Oscillator_t a, Oscillator_t b)
	    {
	      return a.WWRI < b.WWRI;
	    });
  
  int NOST  = test_oscillators.size();
  
  double RGROUP = 1.05;

  // lots of magic 
  while (1) {
    int IELIM = 0;
    
    for (int I = 0; I < NOST - 1; ++I) {

      // an attempt to ease readability
      Oscillator_t  *this_osc = &(test_oscillators[I]);
      Oscillator_t  *next_osc = &(test_oscillators[I+1]);
      
      if (this_osc->WWRI < 1.0 || next_osc->WWRI < 1.0) continue;
      if (next_osc->WWRI > RGROUP * (this_osc->WWRI)) continue;
      
      this_osc->WWRI = exp((this_osc->FF * log(this_osc->WWRI) + next_osc->FF * log(next_osc->WWRI)) / (this_osc->FF + next_osc->FF));
      this_osc->UUI = (this_osc->FF * this_osc->UUI + next_osc->FF * next_osc->UUI) / (this_osc->FF + next_osc->FF);
      this_osc->FF = this_osc->FF + next_osc->FF;
      
      if (this_osc->KKZ != next_osc->KKZ) this_osc->KKZ = 0;
      
      if (this_osc->KKS < 10 || next_osc->KKS < 10) {
	this_osc->KKS = (this_osc->KKS < next_osc->KKS) ? this_osc->KKS : next_osc->KKS;
      } else {
	this_osc->KKS = 30;
      }
      
      if (I < NOST - 1) {
	for (int J = I + 1; J < NOST - 1; ++J) {
	  // an attempt to ease readability
	  Oscillator_t  *j_osc = &(test_oscillators[J]);
	  Oscillator_t  *nj_osc = &(test_oscillators[J + 1]);
	  j_osc->FF  = nj_osc->FF;
	  j_osc->UUI = nj_osc->UUI;
	  j_osc->WWRI = nj_osc->WWRI;
	  j_osc->KKZ = nj_osc->KKZ;
	  j_osc->KKS = nj_osc->KKS;
	}
      }

      // ugg
      ++IELIM;
      test_oscillators[NOST - 1].FF = 0.0;
      test_oscillators[NOST - 1].UUI = 0.0;
      test_oscillators[NOST - 1].WWRI = 0.0;
      test_oscillators[NOST - 1].KKZ = 0;
      test_oscillators[NOST - 1].KKS = 0;
    }
    
    if (IELIM > 0) {
      NOST -= IELIM;
    } else {
      // exit loop
      break;
    }
  }

  // copy test oscillators into the material
  if (NOST > 0) {
    
    for (int I = 0; I < NOST; ++I) {
      Inelastic_t ie_coll;
      
      ie_coll.F   =  test_oscillators[I].FF;
      ie_coll.UI  =  test_oscillators[I].UUI;
      ie_coll.WRI =  test_oscillators[I].WWRI;
      ie_coll.KZ  =  test_oscillators[I].KKZ;
      ie_coll.KS  =  test_oscillators[I].KKS;

      this_material.ie_collision.push_back(ie_coll);
    }

  } else 
    RGROUP = pow(RGROUP, 2);
  
#if 0  

  // std::cout << "E/P in. Grouping factor " << RGROUP << std::endl;

  //
  // ************  Compton (impulse approximation) parameters.
  //

  double IZMAX = 0;

  for(auto m_itr : this_material.elements)
    if(m_itr.theZ > IZMAX) IZMAX = m_itr.theZ;

#endif
  
  // set to zero for /pdatconf.p06 (see label 904 in penelope.f)
  // float tmp = 0 = EB(IZMAX, 10);
  float WISCUT = 200.0;

  // Outer shells with ionisation energies differing by a factor
  // less than RGROUP are grouped as a single shell.

  RGROUP = 1.5;

  // sort oscillators by increasing energy
  std::sort(compton_vector.begin(), compton_vector.end(),
	    [](Compton_t a, Compton_t b)
	    {
	      return a.UIC < b.UIC;
	    });
  
  int IELIM;

  // just to be sure...
  NOSTC = compton_vector.size();

  // GOTO label
 FortranLabel920:
  
  IELIM = 0;
  
  if (NOSTC > 2) {
    for (int I = 0; I < NOST - 1; I++) {

      Compton_t *cmpt     = &compton_vector[I];
      Compton_t *cmpt_nxt = &compton_vector[I+1];
      
      if (cmpt->UIC > WISCUT)
	continue;
      if (cmpt->UIC < 1.0 || cmpt_nxt->UIC < 1.0)
	continue;
      if (cmpt_nxt->UIC > RGROUP * cmpt->UIC)
	continue;
      
      cmpt->UIC = (cmpt->FC * cmpt->UIC + cmpt_nxt->FC * cmpt_nxt->UIC) / (cmpt->FC + cmpt_nxt->FC);
      cmpt->FJ0C = (cmpt->FC * cmpt->FJ0C + cmpt_nxt->FC * cmpt_nxt->FJ0C) / (cmpt->FC + cmpt_nxt->FC);
      cmpt->FC = cmpt->FC + cmpt_nxt->FC;

      if (cmpt->KZC != cmpt_nxt->KZC)
	cmpt->KZC = 0;

      cmpt->KSC = 30;
      
      if (I < NOSTC - 1) {
	for (int J = I + 1; J < NOSTC - 1; J++) {

	  Compton_t *j_cmpt     = &compton_vector[I];
	  Compton_t *j_cmpt_nxt = &compton_vector[I+1];
      
	  j_cmpt->FC   = j_cmpt_nxt->FC;
	  j_cmpt->UIC  = j_cmpt_nxt->UIC;
	  j_cmpt->FJ0C = j_cmpt_nxt->FJ0C;
	  j_cmpt->KZC  = j_cmpt_nxt->KZC;
	  j_cmpt->KSC  = j_cmpt_nxt->KSC;
	}
      }
      IELIM++;

      Compton_t *last_cmpt = &compton_vector[NOSTC-1];
      last_cmpt->FC   = 0.0;
      last_cmpt->UIC  = 0.0;
      last_cmpt->FJ0C = 0.0;
      last_cmpt->KZC  = 0;
      last_cmpt->KSC  = 0;
    }
  }
  if (IELIM > 0) {
    // N.B. this does not change vector size!!
    NOSTC = NOSTC - IELIM;
    
    // FORTRAN!!
    goto  FortranLabel920;
  }

  // Compton scattering model parameters transferred to the final
  // arrays.
  int NOCO = 64;

  if(NOSTC < NOCO) {
    this_material.NOSCCO = NOSTC;

    for(int i = 0; i < this_material.NOSCCO; i++){
      CSUMT = CSUMT - compton_vector[i].FC * compton_vector[i].FJ0C;
    }
    if(fabs(CSUMT) > 1.0e-9){
      // error
      std::cerr << "STOP. Error in grouping the Compton profiles." << std::endl;
      std::cerr << "Residual SUM = " << fabs(CSUMT) << std::endl;
      std::cerr << "and is greater than 1.0e-9" << std::endl;
      std::cerr << "at line " << __LINE__ << " of file " << __FILE__ << std::endl;
      return(-1);
    }

  } else { // (NOSTC >= NOCO)
    RGROUP = pow(RGROUP, 2);
    
    // FORTRAN!!
    goto  FortranLabel920;
  }
  
  return(0);
}

int write_file(Material_t material, std::string output_path)
{

  
  return(0);
}

//////////////////
//////////////////
//////////////////

int test_input(const char * name, Material_t new_material, std::vector<int> Z_test)
{
  // sanity checks
  if(new_material.elements.size() == 0){
    std::cerr << " No input elements input!" << std::endl;
    usage(name);
    return(-1);
  }
  
  // check for duplicate Z values
  std::sort(Z_test.begin(), Z_test.end());
  auto it = std::adjacent_find(Z_test.begin(), Z_test.end());
  bool wasUnique = (it == Z_test.end());
  if(!wasUnique){
    std::cerr << " Duplicate Z values!" << std::endl;
    //std::cerr << " " << *it << std::endl;
    std::cerr << " ";
    for (auto i: Z_test){
      std::cerr << i << ' ';
    }
    std::cerr << std::endl;
    usage(name);
    return(-1);
  }

  return(0);
}

int polish_material(const char* name, Material_t &new_material)
{
  double STF_max = 0.0;
  
  std::vector<AtomicSpec_t> &element_list = new_material.elements;

  for (auto &element : element_list){
    
    if((element.theZ < 1) || (element.theZ > 99)){
      std::cerr << " The atomic number " << element.theZ << " not allowed!" << std::endl;
      std::cerr << " The atomic number must be in the range 1-99." << std::endl;
      usage(name);
      return(-1);
    }
    
    if(element.FBW <= 1.0e-16){
      std::cerr << " The Weight Fraction " << element.FBW << " (for z=" << element.theZ << ") not allowed!" << std::endl;
      std::cerr << " Weight Fractions must be > 1.0e-16." << std::endl;
      usage(name);
      return(-1);
    }
    
    // index off by 1
    element.ATW = atomic_weights[element.theZ - 1];
    
    element.STF = element.FBW / element.ATW ;

    if(element.STF > STF_max)
      STF_max = element.STF;
  }
  
  new_material.ZT = 0.0;
  new_material.AT = 0.0;
  new_material.EXPOT = 0.0;
  
  for (auto &element : element_list){
    
    element.STF /= STF_max;
    
    new_material.ZT += element.theZ * element.STF;
    new_material.AT += element.ATW * element.STF;
    double EnergyTerm = element.theZ * log(excitation_energy[element.theZ - 1]);
    new_material.EXPOT += EnergyTerm * element.STF;
  }

  double AVOG = 6.0221415e23;  // Avogadro's number
  
  new_material.VMOL = AVOG * new_material.RHO / new_material.AT;

  return(0);
}

int get_PENMAT_dir(std::string &the_PenMat_directory)
{
  char * env_data = 0;
  
  if(NULL != (env_data = getenv("DS2_PENMAT"))){
    the_PenMat_directory = env_data;
  }
  else if(NULL != (env_data = getenv("DS2_ROOT"))){
    std::string root_dir = env_data;
    the_PenMat_directory = root_dir + "/penelope_data";
  } else
    the_PenMat_directory = "./penelope_data";
  
  DIR* dir = opendir(the_PenMat_directory.c_str());
  if (!dir) {
    std::cerr << "Failed to open data directory '" << the_PenMat_directory << "'." << std::endl;
    std::cerr << "This uses ENV variables to find penelope data directory: " << std::endl;
    std::cerr << "1st looks for DS2_PENMAT " << std::endl;
    std::cerr << "2nd looks for DS2_ROOT (and uses DS2_ROOT/penelope_data) " << std::endl;
    std::cerr << "3rd looks for local folder ./penelope_data " << std::endl;

    return(-1);
  }

  return(0);
}

void usage(const char * path)
{
  std::string full_name = path;
  std::string base_name;
  size_t pos = full_name.rfind("/");
  if(pos == std::string::npos)
    base_name = full_name;
  else
    base_name = full_name.substr(pos+1);
  
  std::cerr << "Usage: " << std::endl;
  std::cerr << base_name << " mat_name, Z1, WeightFrac1, ... Zn, WeightFracN, Density, outputname" << std::endl;
  std::cerr << "e.g.: " << base_name << " air, 6, 0.000134, 7, 0.755268, 8, 0.231781, 17, 0.012817, 0.001205, air.mcgpu" << std::endl;
  
}

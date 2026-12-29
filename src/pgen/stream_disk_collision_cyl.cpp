// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details

// A stream colliding with a section of accretion disk
// --prob stream_disk_collision --nr_radiation --flux=hlle --nscalar=1 

//========================================================================================
// C header

// C++ headers
#include <algorithm>  // min
#include <cmath>      // sqrt
#include <cstdlib>    // srand
#include <cstring>    // strcmp()
#include <fstream>
#include <iostream>   // endl
#include <limits>
#include <sstream>    // stringstream
#include <stdexcept>  // runtime_error
#include <string>     // c_str()

// Athena++ headers
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "../bvals/bvals.hpp"
#include "../coordinates/coordinates.hpp"
#include "../eos/eos.hpp"
#include "../field/field.hpp"
#include "../globals.hpp"
#include "../hydro/hydro.hpp"
#include "../hydro/srcterms/hydro_srcterms.hpp"
#include "../mesh/mesh.hpp"
#include "../multigrid/multigrid.hpp"
#include "../nr_radiation/integrators/rad_integrators.hpp"
#include "../nr_radiation/radiation.hpp"
#include "../parameter_input.hpp"
#include "../scalars/scalars.hpp"
#include "../units/units.hpp"
#include "../utils/utils.hpp"

static Real temp_unit, l_unit, rho_unit;
static Real vel_unit, time_unit; //derived units
static Real tfloor, tceiling;
static Real dfloor, pfloor, d_amb, p_amb;
int er_max_debug;
Real er_max_print_threshold;

static int bh_grav_flag;
static Real GM_bh;
static Real x_bh, y_bh, z_bh; //BH location
static Real r_excise; //region to excise

static int uniform_stream;
static int inj_inner_x1;
static int inj_outer_x2;
static Real r_inj_thresh;
static Real vx_inj, vy_inj, vz_inj;
static Real rho_inj, temp_inj, h_inj, x_inj, y_inj, z_inj;
static Real rho_norm;

//time step related 
static int force_rhd_timestep; //force radiation timestep (not implemented yet)
Real user_dt;

//disk column setup related
static int include_disk_col;
static Real h_disk_col;
static Real temp_disk_col_mid;
static Real rho_disk_col_mid;
static Real disk_col_scalar_frac;
static int disk_col_grav_flag;
static Real grav_disk_col; //disk column gravity, didn't implement yet
static Real z_disk_col_mid;

//opacity function and table
std::string  opacity_file;
std::string  opacity_type;
static int n_tem;
static int n_rho;
Real kappa_es;
Real t_ion_cgs;

//AMR related
Real max_dens_eps_thresh, min_dens_eps_thresh;
Real max_dens_thresh, min_dens_thresh;
Real max_dis_to_inj_thresh, min_dis_to_bh_thresh;

//frequency integrated free free opacity
Real kappa_ff_planck(Real temp, Real rho);
Real kappa_ff_ross(Real temp, Real rho);
void FreeFreeOpacity(MeshBlock *pmb, AthenaArray<Real> &prim);

//frequency integrated opacity table
static AthenaArray<Real> combine_temp_grid;
static AthenaArray<Real> combine_rho_grid;
static AthenaArray<Real> combine_ross_table;
static AthenaArray<Real> combine_planck_table;
void combineopacity(const Real rho, const Real tgas, Real &kappa_ross, Real &kappa_planck);
void GetCombineOpacity(MeshBlock *pmb, AthenaArray<Real> &prim);
void ReadOpacityTable();

void Phi_BH_DiskGrav(MeshBlock *pmb, const Real time, const Real dt, const AthenaArray<Real> &prim, const AthenaArray<Real> &prim_scalar, const AthenaArray<Real> &bcc, AthenaArray<Real> &cons, AthenaArray<Real> &cons_scalar);

// User-defined boundary conditions for disk simulations
void StreamInjectOuterX2(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void StreamInjectOuterX3(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void RadOuterX2(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh);
void RadOuterX3(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh);

void StreamInjectInnerX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt, int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void DiskInnerX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
		 Real time, Real dt, int il, int iu, int jl, int ju, int kl, int ku, int ngh);

int rad_innerx1_single_dir_flag;
void RadInnerX1(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh);

void DiskOuterX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
		 Real time, Real dt, int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void RadOuterX1(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh);

//user defined reflecting with optional velocity
Real vx_bval_innerx3;
Real vy_bval_innerx3;
void ReflectingInnerX3(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
		       Real time, Real dt,int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void RadReflectingInnerX3(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
			  const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
			  Real time, Real dt, int il, int iu, int jl, int ju, int kl, int ku, int ngh);
void CopyIntensityInnerX3(Real *iri, Real *iro, int li, int lo, int n_ang);

//user history: mass, kinetic energy and radiation flux integrated over the six boundary faces
Real massflux_ix1(MeshBlock *pmb, int iout);
Real massflux_ox1(MeshBlock *pmb, int iout);
Real massflux_ix2(MeshBlock *pmb, int iout);
Real massflux_ox2(MeshBlock *pmb, int iout);
Real massflux_ix3(MeshBlock *pmb, int iout);
Real massflux_ox3(MeshBlock *pmb, int iout);
Real keflux_ix1(MeshBlock *pmb, int iout);
Real keflux_ox1(MeshBlock *pmb, int iout);
Real keflux_ix2(MeshBlock *pmb, int iout);
Real keflux_ox2(MeshBlock *pmb, int iout);
Real keflux_ix3(MeshBlock *pmb, int iout);
Real keflux_ox3(MeshBlock *pmb, int iout);
Real radflux_ix1(MeshBlock *pmb, int iout);
Real radflux_ox1(MeshBlock *pmb, int iout);
Real radflux_ix2(MeshBlock *pmb, int iout);
Real radflux_ox2(MeshBlock *pmb, int iout);
Real radflux_ix3(MeshBlock *pmb, int iout);
Real radflux_ox3(MeshBlock *pmb, int iout);

Real RadTimeStep(MeshBlock *pmb){
  // //leave the option to force radiation timestep
  // if (force_rhd_timestep==1) {
  //   Real crat = Constants::speed_of_light_cgs/vel_unit; 
  //   Real cfl = pmb->pmy_mesh->cfl_number;
  // //loop over cells to find minimal timestep
  // }
  
  if (user_dt>0.0){
    return user_dt;
  }else{
    return pmb->pmy_mesh->dt;
  }
}

int RefinementCondition(MeshBlock *pmb);

//initial disk related
namespace{
  static int include_disk;
  //similar to default disk.cpp initializetion, note the disk is initialized with vertically isothermla
  Real gm0, r0, rho0, dslope, cs2_r0, cs2_slope; //rename its pslope, p_over_r
  Real press_ratio; //ratio between gas and radiation pressure, only used for initialization
  void GetCylCoord(Real &rad, Real &phi, Real &z_cyl, Real x, Real y, Real z);
  void GetCartCoord(Real &rad, Real &phi, Real &z_cyl, Real x, Real y, Real z);
  Real DenProfileCyl(const Real rad, const Real phi, const Real z);
  Real PoverR(const Real rad, const Real phi, const Real z);
  int bval_press_match_flag; //flag that uses pressure profile to set boundary pressure 
  Real bval_match_dfloor_multipy; //only apply keplerian velocity for gas above this value
  Real VelPhiProfileCyl(const Real rad, const Real phi, const Real z);
  int solve_init_eq_temp; //during initialization, solve t_gas=t_rad that makes total pressure supports disk
}

//========================================================================================
//! \fn void Mesh::InitUserMeshData(ParameterInput *pin)
//  \brief Function to initialize problem-specific data in mesh class.  Can also be used
//  to initialize variables which are global to (and therefore can be passed to) other
//  functions in this file.  Called in Mesh constructor.
//========================================================================================


void Mesh::InitUserMeshData(ParameterInput *pin) {

  int blocksizex1 = pin->GetOrAddInteger("meshblock", "nx1", 1);
  int blocksizex2 = pin->GetOrAddInteger("meshblock", "nx2", 1);
  int blocksizex3 = pin->GetOrAddInteger("meshblock", "nx3", 1);
  Real x1length = mesh_size.nx1+1+2*NGHOST;

  temp_unit = pin->GetReal("problem", "temp_unit");
  l_unit = pin->GetReal("problem", "l_unit");
  rho_unit = pin->GetReal("problem", "rho_unit");
  vel_unit = pin->GetReal("problem", "vel_unit");
  time_unit = l_unit/vel_unit;

  tfloor = pin->GetOrAddReal("radiation", "tfloor", 0.001);
  tceiling = pin->GetOrAddReal("radiation", "tceiling", 1.0e8);
  dfloor = pin->GetOrAddReal("hydro", "dfloor", 0.001);
  pfloor = pin->GetOrAddReal("hydro", "pfloor", 0.001);
  d_amb = pin->GetOrAddReal("problem", "d_amb", 0.0001);
  p_amb = pin->GetOrAddReal("problem", "p_amb", 0.001);

  er_max_debug = pin->GetOrAddInteger("radiation", "er_max_debug", 0);
  er_max_print_threshold = pin->GetOrAddReal("radiation", "er_max_print_threshold", HUGE_NUMBER);

  bh_grav_flag = pin->GetOrAddInteger("problem", "bh_grav_flag", 0);
  GM_bh = pin->GetOrAddReal("problem", "GM_bh", 1.0);
  x_bh = pin->GetOrAddReal("problem", "x_bh", 0.0);
  y_bh = pin->GetOrAddReal("problem", "y_bh", 0.0);
  z_bh = pin->GetOrAddReal("problem", "z_bh", 0.0);
  r_excise = pin->GetOrAddReal("problem", "r_excise", 100.0);

  //these are related to a column (or a slab) of disk
  include_disk_col = pin->GetOrAddInteger("problem", "include_disk_col", 0);
  h_disk_col = pin->GetOrAddReal("problem", "h_disk_col", 1.0);
  temp_disk_col_mid = pin->GetOrAddReal("problem", "temp_disk_col_mid", 0.0);
  rho_disk_col_mid = pin->GetOrAddReal("problem", "rho_disk_col_mid", 0.0);
  z_disk_col_mid = pin->GetOrAddReal("problem", "z_disk_col_mid", 0.0);
  disk_col_grav_flag = pin->GetOrAddInteger("problem", "disk_col_grav_flag", 0);
  grav_disk_col = pin->GetOrAddReal("problem", "grav_disk_col", 0.0);
  disk_col_scalar_frac = pin->GetOrAddReal("problem", "disk_col_scalar_frac", 4.0); //number of scale heigh to paint disk column scalar

  uniform_stream = pin->GetOrAddInteger("problem", "uniform_stream", 0);
  inj_inner_x1 = pin->GetOrAddInteger("problem", "inj_inner_x1", 0);
  inj_outer_x2 = pin->GetOrAddInteger("problem", "inj_outer_x2", 0);
  r_inj_thresh = pin->GetOrAddReal("problem", "r_inj_thresh", 0.0);
  h_inj = pin->GetOrAddReal("problem", "h_inj", 1.0);
  x_inj = pin->GetOrAddReal("problem", "x_inj", 0.0);
  y_inj = pin->GetOrAddReal("problem", "y_inj", 0.0);
  z_inj = pin->GetOrAddReal("problem", "z_inj", 0.0);
  rho_inj = pin->GetOrAddReal("problem", "rho_inj", 0.0);
  rho_norm = pin->GetOrAddReal("problem", "rho_norm", 1.0);
  temp_inj = pin->GetOrAddReal("problem", "temp_inj", 0.0);
  vx_inj = pin->GetOrAddReal("problem", "vx_inj", 0.0);
  vy_inj = pin->GetOrAddReal("problem", "vy_inj", 0.0);
  vz_inj = pin->GetOrAddReal("problem", "vz_inj", 0.0);

  user_dt = pin->GetOrAddReal("problem", "user_dt", -1.0);

  vx_bval_innerx3 = pin->GetOrAddReal("problem", "vx_bval_innerx3", 0.0);
  vy_bval_innerx3 = pin->GetOrAddReal("problem", "vy_bval_innerx3", 0.0);
  rad_innerx1_single_dir_flag = pin->GetOrAddInteger("problem", "rad_innerx1_single_dir_flag", 0);

  //opacity
  kappa_es = pin->GetOrAddReal("problem", "kappa_es", 0.34);
  opacity_file = pin->GetOrAddString("problem", "opacity_file", "None");
  opacity_type = pin->GetOrAddString("problem", "opacity_type", "freefree");
  n_rho = pin->GetOrAddInteger("problem" ,"n_rho", 70);
  n_tem = pin->GetOrAddInteger("problem" ,"n_tem", 140);
  t_ion_cgs = pin->GetOrAddInteger("problem" ,"t_ion_cgs", 1.0e4);

  //AMR thresholds
  max_dens_eps_thresh = pin->GetOrAddReal("problem", "max_dens_eps_thresh", 1.0e8);
  min_dens_eps_thresh = pin->GetOrAddReal("problem", "min_dens_eps_thresh", 1.0e-8);
  max_dens_thresh = pin->GetOrAddReal("problem", "max_dens_thresh", 1.0e8);
  min_dens_thresh = pin->GetOrAddReal("problem", "min_dens_thresh", 1.0e-8);
  max_dis_to_inj_thresh = pin->GetOrAddReal("problem", "max_dis_to_inj_thresh", 1.0e2);
  min_dis_to_bh_thresh = pin->GetOrAddReal("problem", "min_dis_to_bh_thresh", 1.0e2);

  //full disk params
  include_disk = pin->GetOrAddInteger("problem", "include_disk", 0);
  
  gm0 = GM_bh;
  press_ratio = pin->GetOrAddReal("problem", "press_ratio", 1.0e-2);
  bval_press_match_flag = pin->GetOrAddInteger("problem", "bval_press_match_flag", 0);
  bval_match_dfloor_multipy = pin->GetOrAddReal("problem", "bval_match_dfloor_multipy", 1.0);
  solve_init_eq_temp = pin->GetOrAddInteger("problem", "solve_init_eq_temp", 0);

  // Get parameters for initial density and velocity
  r0 = pin->GetOrAddReal("problem", "r0", 1.0);
  rho0 = pin->GetOrAddReal("problem", "rho0", 1.0);
  dslope = pin->GetOrAddReal("problem", "dslope", -0.5);
  
  // Get parameters of initial pressure and cooling parameters
  if (NON_BAROTROPIC_EOS) {
    cs2_r0 = pin->GetOrAddReal("problem", "cs2_r0", 0.0025);
    cs2_slope = pin->GetOrAddReal("problem", "cs2_slope", 0.0);
    //gamma_gas = pin->GetReal("hydro","gamma");
  } else {
    cs2_r0 = SQR(pin->GetReal("hydro","iso_sound_speed"));
  }
  //Real float_min = std::numeric_limits<float>::min();
  //Omega0 = pin->GetOrAddReal("orbital_advection","Omega0",0.0);
  
  EnrollUserExplicitSourceFunction(Phi_BH_DiskGrav);

  EnrollUserTimeStepFunction(RadTimeStep);
  if (adaptive==true)
   EnrollUserRefinementCondition(RefinementCondition);


  // enroll user-defined boundary condition

  //inner x1, with gravity, injected from left, or disk
  if (mesh_bcs[BoundaryFace::inner_x1] == GetBoundaryFlag("user")) {
    if (inj_outer_x2==0){
      if (inj_inner_x1==1){
	EnrollUserBoundaryFunction(BoundaryFace::inner_x1, StreamInjectInnerX1);
      }else if (include_disk==1){
	EnrollUserBoundaryFunction(BoundaryFace::inner_x1, DiskInnerX1);
      }
    }//not outer x2 injection
    
    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)
      EnrollUserRadBoundaryFunction(BoundaryFace::inner_x1, RadInnerX1);
  }
  
  //outer x1, with disk, 
  if (mesh_bcs[BoundaryFace::outer_x1] == GetBoundaryFlag("user") && include_disk==1) {
    EnrollUserBoundaryFunction(BoundaryFace::outer_x1, DiskOuterX1);
    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)
      EnrollUserRadBoundaryFunction(BoundaryFace::outer_x1, RadOuterX1);
  }

  //inner x3, reflecting 
  if (mesh_bcs[BoundaryFace::inner_x3] == GetBoundaryFlag("user")) {
    EnrollUserBoundaryFunction(BoundaryFace::inner_x3, ReflectingInnerX3);
    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
      EnrollUserRadBoundaryFunction(BoundaryFace::inner_x3, RadReflectingInnerX3);
    }
  }

  //outer x3, no gravity, inject from top
  if (mesh_bcs[BoundaryFace::outer_x3] == GetBoundaryFlag("user")) {
    if (inj_outer_x2==0 && inj_inner_x1==0)
      EnrollUserBoundaryFunction(BoundaryFace::outer_x3, StreamInjectOuterX3);
    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)
      EnrollUserRadBoundaryFunction(BoundaryFace::outer_x3, RadOuterX3);
  }

  //outer x2, not used
  if (mesh_bcs[BoundaryFace::outer_x2] == GetBoundaryFlag("user")) {
    if (inj_outer_x2==1 && inj_inner_x1==0)
      EnrollUserBoundaryFunction(BoundaryFace::outer_x2, StreamInjectOuterX2);
    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)
      EnrollUserRadBoundaryFunction(BoundaryFace::outer_x2, RadOuterX2);
  }
  
  
  //load talbe
  if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
    //nfre = pin->GetOrAddInteger("radiation", "n_frequency", 1);
    if (opacity_file != "None"){
      //if (nfre>1){
      //	MultiReadOpacityTable();
      //}else{
	ReadOpacityTable();
	//}

    }//load opacity table

  }

  //enroll user history outputs: mass, KE and radiation flux integrated over the six boundary faces
  int n_user_hist = 12;
  if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED) n_user_hist = 18;
  AllocateUserHistoryOutput(n_user_hist);
  EnrollUserHistoryOutput(0, massflux_ix1, "massflux_ix1");//mass flux inner x1
  EnrollUserHistoryOutput(1, massflux_ox1, "massflux_ox1");//mass flux outer x1
  EnrollUserHistoryOutput(2, massflux_ix2, "massflux_ix2");//mass flux inner x2
  EnrollUserHistoryOutput(3, massflux_ox2, "massflux_ox2");//mass flux outer x2
  EnrollUserHistoryOutput(4, massflux_ix3, "massflux_ix3");//mass flux inner x3
  EnrollUserHistoryOutput(5, massflux_ox3, "massflux_ox3");//mass flux outer x3
  EnrollUserHistoryOutput(6, keflux_ix1, "keflux_ix1");//kinetic energy flux inner x1
  EnrollUserHistoryOutput(7, keflux_ox1, "keflux_ox1");//kinetic energy flux outer x1
  EnrollUserHistoryOutput(8, keflux_ix2, "keflux_ix2");//kinetic energy flux inner x2
  EnrollUserHistoryOutput(9, keflux_ox2, "keflux_ox2");//kinetic energy flux outer x2
  EnrollUserHistoryOutput(10, keflux_ix3, "keflux_ix3");//kinetic energy flux inner x3
  EnrollUserHistoryOutput(11, keflux_ox3, "keflux_ox3");//kinetic energy flux outer x3
  if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
    EnrollUserHistoryOutput(12, radflux_ix1, "radflux_ix1");//radiation flux inner x1
    EnrollUserHistoryOutput(13, radflux_ox1, "radflux_ox1");//radiation flux outer x1
    EnrollUserHistoryOutput(14, radflux_ix2, "radflux_ix2");//radiation flux inner x2
    EnrollUserHistoryOutput(15, radflux_ox2, "radflux_ox2");//radiation flux outer x2
    EnrollUserHistoryOutput(16, radflux_ix3, "radflux_ix3");//radiation flux inner x3
    EnrollUserHistoryOutput(17, radflux_ox3, "radflux_ox3");//radiation flux outer x3
  }

  return;
}

void MeshBlock::InitUserMeshBlockData(ParameterInput *pin)
{
  int blocksizex1 = pin->GetOrAddInteger("meshblock", "nx1", 1);
  int blocksizex2 = pin->GetOrAddInteger("meshblock", "nx2", 1);
  int blocksizex3 = pin->GetOrAddInteger("meshblock", "nx3", 1);

  blocksizex1 += 2*(NGHOST);
  if (blocksizex2 >1) blocksizex2 += 2*(NGHOST);
  if (blocksizex3 >1) blocksizex3 += 2*(NGHOST);

  
  AllocateRealUserMeshBlockDataField(1); 
  ruser_meshblock_data[0].NewAthenaArray(6,blocksizex3, blocksizex2, blocksizex1); //store external grav source

  //store fofc flag   //fofc?
  //AllocateIntUserMeshBlockDataField(1); 
  //iuser_meshblock_data[0].NewAthenaArray(1,blocksizex3, blocksizex2, blocksizex1); //store external source

  Real x1_l= pcoord->x1f(is); 
  Real x1_u = pcoord->x1f(ie);
  Real x2_l = pcoord->x2f(js);
  Real x2_u = pcoord->x2f(je);
  Real x3_l = pcoord->x3f(ks);
  Real x3_u = pcoord->x3f(ke);

  AllocateUserOutputVariables(6);
  SetUserOutputVariableName(0, "GravSrc_x1");
  SetUserOutputVariableName(1, "GravSrc_x2");
  SetUserOutputVariableName(2, "GravSrc_x3");
  SetUserOutputVariableName(3, "GravSrc_ke");
  SetUserOutputVariableName(4, "dt");
  SetUserOutputVariableName(5, "rho");

  //enroll opacity function here
  if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
    if (pnrrad->nfreq==1){
      if (opacity_type=="table"){
	pnrrad->EnrollOpacityFunction(GetCombineOpacity);//
      }else if (opacity_type=="freefree"){
	pnrrad->EnrollOpacityFunction(FreeFreeOpacity);
      }
      if (Globals::my_rank==0 && gid==0)
	std::cout<<"Using Opacity Type:"<<opacity_type<<std::endl;
	
    }//otherwise  multigroup

    //assign temperature limits to radiation
    int nc1 = block_size.nx1 + 2*NGHOST;
    int nc2 = (block_size.nx2 > 1) ? block_size.nx2 + 2*NGHOST : 1;
    int nc3 = (block_size.nx3 > 1) ? block_size.nx3 + 2*NGHOST : 1;
    for (int k=0; k<nc3; ++k){
      for (int j=0; j<nc2; ++j){
        for (int i=0; i<nc1; ++i){
          pnrrad->t_ceiling_(k,j,i) = tceiling;
	  pnrrad->t_floor_(k,j,i) = tfloor;
	}
      }
    }
  
  }

  return;
}

int RefinementCondition(MeshBlock *pmb){ 

  AthenaArray<Real> &w = pmb->phydro->w;
  Real maxeps = 0.0;
  Real max_dens = 0.0;
  Real max_dis_to_inj = 0.0;
  Real min_dis_to_bh = 1.0e8;
  
  //int current_level = pmb->pmy_mesh->get_current_level();//pmb->loc.level - pmb->pmy_mesh->root_level;

  for (int k=pmb->ks; k<=pmb->ke; k++) {
    for (int j=pmb->js; j<=pmb->je; j++) {
      for (int i=pmb->is; i<=pmb->ie; i++) {
	
	Real epsr = (std::abs(w(IDN,k,j,i+1) - 2.0*w(IDN,k,j,i) + w(IDN,k,j,i-1))
		     + std::abs(w(IDN,k,j+1,i) - 2.0*w(IDN,k,j,i) + w(IDN,k,j-1,i))
		     + std::abs(w(IDN,k+1,j,i) - 2.0*w(IDN,k,j,i) + w(IDN,k-1,j,i)));///w(IDN,k,j,i);
	
	// Real epsp = (std::abs(w(IPR,k,j,i+1) - 2.0*w(IPR,k,j,i) + w(IPR,k,j,i-1))
	//             + std::abs(w(IPR,k,j+1,i) - 2.0*w(IPR,k,j,i) + w(IPR,k,j-1,i)))
	//             /w(IPR,k,j,i);
	// Real eps = std::max(epsr, epsp);
	
	Real x1v = pmb->pcoord->x1v(i);
	Real x2v = pmb->pcoord->x2v(j);
	Real x3v = pmb->pcoord->x3v(k);

	Real x_now, y_now, z_now;
	GetCartCoord(x_now, y_now, z_now, x1v, x2v, x3v);
	
	Real dis_to_inj = sqrt((x_now - x_inj) * (x_now - x_inj)
			       + (y_now - y_inj) * (y_now - y_inj)
			       + (z_now - z_inj) * (z_now - z_inj));

	Real dis_to_bh  = sqrt((x_now - x_bh) * (x_now - x_bh)
			       + (y_now - y_bh) * (y_now - y_bh)
			       + (z_now - z_bh) * (z_now - z_bh));
	
	maxeps = std::max(maxeps, epsr);
	max_dens = std::max(max_dens, w(IDN,k,j,i));
	max_dis_to_inj = std::max(max_dis_to_inj, dis_to_inj);
	min_dis_to_bh = std::min(min_dis_to_bh, dis_to_bh);
	
      }//i
    }//j
  }//k

  //printf("%g %g %g %g\n", max_dis_to_inj, min_dis_to_bh, maxeps, max_dens);

  if (max_dis_to_inj < max_dis_to_inj_thresh) return 1;
  if (min_dis_to_bh < min_dis_to_bh_thresh) return 1;
  if (maxeps > max_dens_eps_thresh && max_dens > max_dens_thresh) return 1;
  if (maxeps < min_dens_eps_thresh || max_dens < min_dens_thresh) return -1;
  
  return 0;
}


void Mesh::UserWorkInLoop(){
  //find pressure increase region
  for(int nb=0; nb<nblocal; ++nb){ //loop over meshblocks on the same core
    MeshBlock *pmb = my_blocks(nb);

    Hydro *phydro = pmb->phydro;
    Coordinates *pcoord = pmb->pcoord;
    Real gamma_gas = pmb->peos->GetGamma();

    for(int k=pmb->ks; k<=pmb->ke; k++){
      for(int j=pmb->js; j<=pmb->je; j++){
    	for(int i=pmb->is; i<=pmb->ie; i++){

	  // debug
	  for (int n=0; n<(NHYDRO); n++){
	    if (!std::isfinite(phydro->u(n,k,j,i))){
	      std::stringstream msg;
	      msg << "### FATAL ERROR: NaN detected in hydro conserved vars"
	          << " x1v=" << pcoord->x1v(i)
	          << " x2v=" << pcoord->x2v(j)
	          << " x3v=" << pcoord->x3v(k)
	          << " n=" << n
	          << " IEN=" << phydro->u(IEN,k,j,i)
	          << " IDN=" << phydro->u(IDN,k,j,i)
	          << " gid=" << pmb->gid
	          << " k=" << k << " j=" << j << " i=" << i << std::endl;
	      ATHENA_ERROR(msg);
	    }
	  }

	  // limit velocity: update both primitives and conservatives so that the
	  // next ConsToPrim does not overwrite the limiter
	  Real vel1 = phydro->w(IVX,k,j,i);
	  Real vel2 = phydro->w(IVY,k,j,i);
	  Real vel3 = phydro->w(IVZ,k,j,i);
	  Real c_light = Constants::speed_of_light_cgs/vel_unit;
	  Real vel_mag = sqrt(vel1*vel1 + vel2*vel2 + vel3*vel3);

	  if (vel_mag >= c_light){
	    Real v1n = (vel1 >=0) ? std::min(vel1, 0.99*c_light) : std::max(vel1, -0.99*c_light);
	    Real v2n = (vel2 >=0) ? std::min(vel2, 0.99*c_light) : std::max(vel2, -0.99*c_light);
	    Real v3n = (vel3 >=0) ? std::min(vel3, 0.99*c_light) : std::max(vel3, -0.99*c_light);
	    phydro->w(IVX,k,j,i) = v1n;
	    phydro->w(IVY,k,j,i) = v2n;
	    phydro->w(IVZ,k,j,i) = v3n;
	    Real dens = phydro->u(IDN,k,j,i);
	    if (NON_BAROTROPIC_EOS){
	      // preserve internal energy, replace kinetic energy
	      Real ke_old = 0.5*(SQR(phydro->u(IM1,k,j,i))+SQR(phydro->u(IM2,k,j,i))
	                         +SQR(phydro->u(IM3,k,j,i)))/dens;
	      Real ke_new = 0.5*dens*(v1n*v1n + v2n*v2n + v3n*v3n);
	      phydro->u(IEN,k,j,i) += (ke_new - ke_old);
	    }
	    phydro->u(IM1,k,j,i) = dens*v1n;
	    phydro->u(IM2,k,j,i) = dens*v2n;
	    phydro->u(IM3,k,j,i) = dens*v3n;
	  }

	  //temporary test, temperature ceiling also add to gas
	  if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
	    Real t_ceiling = pmb->pnrrad->t_ceiling_(k,j,i);
	    Real t_now = phydro->w(IPR,k,j,i) / phydro->w(IDN,k,j,i);

	    if (t_now > t_ceiling){
	      Real dens = phydro->u(IDN,k,j,i);
	      Real ke = 0.5*(SQR(phydro->u(IM1,k,j,i))+SQR(phydro->u(IM2,k,j,i))
			   +SQR(phydro->u(IM3,k,j,i)))/dens;
	      phydro->w(IPR,k,j,i) = t_ceiling * phydro->w(IDN,k,j,i);
	      phydro->u(IEN,k,j,i) = ke + t_ceiling * dens/(gamma_gas - 1.0);
	    }
	  }

	  //excise BH ISCO
	  Real x1v = pcoord->x1v(i);
	  Real x2v = pcoord->x2v(j);
	  Real x3v = pcoord->x3v(k);

	  Real x, y, z;
	  GetCartCoord(x, y, z, x1v, x2v, x3v);
	  Real r = sqrt((x - x_bh) * (x - x_bh)
			+ (y - y_bh) * (y - y_bh)
			+ (z - z_bh) * (z - z_bh));

	  if (r < r_excise){

	    phydro->w(IDN,k,j,i) = dfloor;
	    phydro->w(IVX,k,j,i) = 0.0;
	    phydro->w(IVY,k,j,i) = 0.0;
	    phydro->w(IVZ,k,j,i) = 0.0;
	    phydro->w(IPR,k,j,i) = pfloor;

	    // also update the conservatives
	    phydro->u(IDN,k,j,i) = dfloor;
	    phydro->u(IM1,k,j,i) = 0.0;
	    phydro->u(IM2,k,j,i) = 0.0;
	    phydro->u(IM3,k,j,i) = 0.0;
	    if (NON_BAROTROPIC_EOS){
	      phydro->u(IEN,k,j,i) = pfloor/(gamma_gas - 1.0);
	    }

	    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
	      for (int ifr=0; ifr<pmb->pnrrad->nfreq; ++ifr){
		for(int n=0; n<pmb->pnrrad->nang; ++n){
		  int ang=ifr * pmb->pnrrad->nang+n;
		  pmb->pnrrad->ir(k,j,i,ang) = 1.0e-20;
		}
	      }
	    }//end rad
	  }//r_excise


	}//i
      }//j
    }//k
  }//loop over meshblocks

  //find Er increase region
  
  //additional radiation debug
  if ((NR_RADIATION_ENABLED || IM_RADIATION_ENABLED) && er_max_debug>0){
    Real local_max_er=0.0, local_max_tgas=1.0e-24;
    int i_local=-1, j_local=-1, k_local=-1, gid_local=-1;
    Real local_x1v=-1.0, local_x2v=-1.0, local_x3v=-1.0;
    Real local_sigmas=0, local_sigmap=0, local_sigmaa=0;
    Real local_dens=0, local_vx1=0, local_vx2=0, local_vx3=0;
    
    for(int nb=0; nb<nblocal; ++nb){ //loop over meshblocks on the same core

      MeshBlock *pmb = my_blocks(nb);
      NRRadiation *prad = pmb->pnrrad;
      Hydro *phydro = pmb->phydro;
      Coordinates *pcoord = pmb->pcoord;

      for(int k=pmb->ks; k<=pmb->ke; k++){
	for(int j=pmb->js; j<=pmb->je; j++){
	  for(int i=pmb->is; i<=pmb->ie; i++){
	    Real er_now = 0.0;
	    for (int n=0; n<prad->nang; ++n){
	      er_now += prad->wmu(n) * prad->ir(k,j,i,n);
	    }
	    Real tgas_now = pmb->phydro->w(IPR,k,j,i)/pmb->phydro->w(IDN,k,j,i);

	    if (er_now > local_max_er){
	      local_max_er = er_now;
	      i_local=i; j_local=j; k_local=k;
	      gid_local = pmb->gid;
	      local_x1v = pcoord->x1v(i);
	      local_x2v = pcoord->x2v(j);
	      local_x3v = pcoord->x3v(k);
	      //other physical variables
	      //single frequency
	      local_sigmas = prad->sigma_s(k,j,i,0);
	      local_sigmap = prad->sigma_p(k,j,i,0);
	      local_sigmaa = prad->sigma_a(k,j,i,0);
	      local_dens = phydro->w(IDN,k,j,i);
	      local_vx1 = phydro->w(IVX,k,j,i);
	      local_vx2 = phydro->w(IVY,k,j,i);
	      local_vx3 = phydro->w(IVZ,k,j,i);
	    }
	    if (tgas_now > local_max_tgas)
	      local_max_tgas = tgas_now;
	  }
	}
      }
      
    }//loop over meshblocks

    if (local_max_er > er_max_print_threshold){
      std::cout<< "### LARGE E_r: Local radiation energy is larger than threshold at t=" << time
	       << " x1v=" << local_x1v
	       << " x2v=" << local_x2v
	       << " x3v=" << local_x3v
	       << " max_er=" << local_max_er
	       << " max_tgas=" << local_max_tgas
	       << " sigmas=" << local_sigmas << " sigmaa=" << local_sigmaa << " sigmap=" << local_sigmap
	       << " dens=" << local_dens
	       << " vx1=" << local_vx1 << " vx2=" << local_vx2 << " vx3=" << local_vx3
	       << " gid=" << gid_local
	       << " k=" << k_local << " j=" << j_local << " i=" << i_local
	       << " rank=" << Globals::my_rank
	       << std::endl;
    }
    
  }//radiation debug
  
}

void MeshBlock::UserWorkBeforeOutput(ParameterInput *pin){
  for(int k=ks; k<=ke; k++){
    for(int j=js; j<=je; j++){
      for(int i=is; i<=ie; i++){
  	user_out_var(0,k,j,i) = ruser_meshblock_data[0](0,k,j,i);
   	user_out_var(1,k,j,i) = ruser_meshblock_data[0](1,k,j,i);
   	user_out_var(2,k,j,i) = ruser_meshblock_data[0](2,k,j,i);
   	user_out_var(3,k,j,i) = ruser_meshblock_data[0](3,k,j,i);
        user_out_var(4,k,j,i) = ruser_meshblock_data[0](4,k,j,i);
        user_out_var(5,k,j,i) = ruser_meshblock_data[0](5,k,j,i);
        //user_out_var(6,k,j,i) = iuser_meshblock_data[0](0,k,j,i);
      }
     }
   }

}

//========================================================================================
//! \fn void MeshBlock::ProblemGenerator(ParameterInput *pin)
//  \brief Initializes Keplerian accretion disk.
//========================================================================================

void MeshBlock::ProblemGenerator(ParameterInput *pin) {

  Real gamma_gas = peos->GetGamma();

  //  Initialize density and momenta
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      for (int i=is; i<=ie; ++i) {

	//current coordinate
	Real x_now = pcoord->x1v(i);
	Real y_now = pcoord->x2v(j);
	Real z_now = pcoord->x3v(k);
	Real dis_now = (z_now - z_disk_col_mid);

	Real dens_now = pin->GetReal("hydro", "dfloor");
	Real pgas_now = pin->GetReal("hydro", "pfloor");

	//add the disk if a disk is included
	if (include_disk_col==1 && fabs(dis_now)<(disk_col_scalar_frac * h_disk_col)){
	  dens_now = rho_disk_col_mid * exp(-SQR(dis_now)/SQR(h_disk_col)/2.0);
	  pgas_now = dens_now * temp_disk_col_mid;
	}
	
	Real d0 = 0.0; //paint the disk gas
        d0 = fabs(dis_now) > disk_col_scalar_frac * h_disk_col ? d0 : 1.0;

	dens_now = std::max(dens_now, d_amb);
	pgas_now = std::max(pgas_now, p_amb);

        phydro->u(IDN,k,j,i) = dens_now;
        phydro->u(IM1,k,j,i) = 0.0;
        phydro->u(IM2,k,j,i) = 0.0;
        phydro->u(IM3,k,j,i) = 0.0;
	
	if (NON_BAROTROPIC_EOS) {
          //phydro->u(IEN,k,j,i) = (rho_now*temp_iso)/(gamma_gas - 1.0);
	  phydro->u(IEN,k,j,i) = pgas_now/(gamma_gas - 1.0);
          phydro->u(IEN,k,j,i) += 0.5*(SQR(phydro->u(IM1,k,j,i))+SQR(phydro->u(IM2,k,j,i))
                                       + SQR(phydro->u(IM3,k,j,i)))/phydro->u(IDN,k,j,i);
	}//end non barotropic


	Real temp_disk, trad_disk;
	if (include_disk){
	  
	  //convert to cylindral coordinate
	  Real rad, phi, z_cyl;
	  GetCylCoord(rad, phi, z_cyl, x_now, y_now, z_now);
	  Real cos_phi = cos(phi);
	  Real sin_phi = sin(phi);

	  Real dens_disk = DenProfileCyl(rad, phi, z_cyl);

	  //set radiation and gas temperature
	  //using total pressure and initial gas temperature
	  temp_disk = PoverR(rad, phi, z_cyl) * press_ratio;
	  Real trad4 = 3.0 * PoverR(rad, phi, z_cyl) * dens_disk * (1.0 - press_ratio) / pnrrad->prat;
	  trad_disk = std::sqrt(std::sqrt(trad4));

	  if (solve_init_eq_temp == 1){
	    Real temp_eq;
	    Real dens_disk_ = std::max(dens_disk, d_amb);
	    Real coef4_ = pnrrad->prat / 3.0 / dens_disk_;
	    Real const_ = -PoverR(rad, phi, z_cyl);
	    int bad_cell_flag = FouthPolyRoot(coef4_, const_, temp_eq);
	    if (bad_cell_flag != -1 && !std::isnan(temp_eq)){
	      temp_disk = temp_eq;
	      trad_disk = temp_eq;
	    }
	  }

	  if (dens_disk > d_amb){

	    Real vel_phi_disk = VelPhiProfileCyl(rad, phi, z_cyl);

	    phydro->u(IDN,k,j,i) = dens_disk;
	    phydro->u(IM1,k,j,i) = 0.0;
	    phydro->u(IM2,k,j,i) = dens_disk * vel_phi_disk;
	    phydro->u(IM3,k,j,i) = 0.0;
	    
	    if (NON_BAROTROPIC_EOS){
	      phydro->u(IEN,k,j,i) = temp_disk * phydro->u(IDN,k,j,i)/(gamma_gas - 1.0);
	      phydro->u(IEN,k,j,i) += 0.5*(SQR(phydro->u(IM1,k,j,i))+SQR(phydro->u(IM2,k,j,i))
					   + SQR(phydro->u(IM3,k,j,i)))/phydro->u(IDN,k,j,i);
	    
	    }
	    
	  }//end above dfloor
	}//end include disk

	if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
	  
	  Real temp_now = pgas_now / dens_now;

	  //when including disk, use disk temperature profile
	  if (include_disk ==1 ){
	    Real rad, phi, z_cyl;
	    GetCylCoord(rad, phi, z_cyl, x_now, y_now, z_now);
	    Real dens_disk = DenProfileCyl(rad, phi, z_cyl);

	    if (dens_disk > d_amb){
	      temp_now = trad_disk;
	      //Real temp_disk = PoverR(rad, phi, z_cyl) * press_ratio;
	      //temp_now = temp_disk;
	    }//end above dfloor
	  }

	  //when includin gdisk column, use assumption of gas and radiation in equilibrium at mid plane
	  if (include_disk_col==1 && fabs(dis_now)<(disk_col_scalar_frac * h_disk_col)){
	    Real prad_eq = (1.0/press_ratio -1.0) * pgas_now / pnrrad->prat;
	    Real trad4 = 3.0 * prad_eq;
	    temp_now = std::sqrt(std::sqrt(trad4));
	    //printf("press_ratio:%g, prad_eq:%g, temp_now: %g\n", press_ratio, prad_eq, temp_now);
	  }

	  Real rho_cgs = dens_now * rho_unit;
	  Real temp_cgs = temp_now * temp_unit;
	  Real kappa_unit = 1.0 / rho_unit / l_unit;

	  Real kappa_s, kappa_ross, kappa_planck;

	  // electron scattering opacity, hard coded for now
	  kappa_s = kappa_es;
	  if (temp_cgs < t_ion_cgs)
	    kappa_s = 1.0e-12;
	  Real T_dust = 4.0e3;//where roughly opacity rises again due to dust, what to do for this?

	  //approximated, intiial use free-free opacity
	  kappa_ross = kappa_ff_ross(temp_now, dens_now);
	  kappa_planck = kappa_ff_planck(temp_now, dens_now);
	  pnrrad->sigma_s(k,j,i,0) = dens_now * (kappa_s / kappa_unit); //scatter
	  pnrrad->sigma_a(k,j,i,0) = dens_now * (kappa_ross / kappa_unit); //rosseland mean
	  pnrrad->sigma_pe(k,j,i,0) = dens_now * (kappa_planck / kappa_unit); //planck mean
	  pnrrad->sigma_p(k,j,i,0) = dens_now * (kappa_planck / kappa_unit);//planck mean


	  //initialize intensity
	  for (int ifr=0; ifr<pnrrad->nfreq; ++ifr){
	    Real frac = 0.0;
	    //Real nu_low = (ifr == 0) ? pnrrad->nu_min : pnrrad->nu_grid(ifr);
	    if (pnrrad->nfreq==1){
	      frac = 1.0;
	    }else{
	      Real nu_low = pnrrad->nu_grid(ifr);
	      if (ifr==pnrrad->nfreq-1){
		frac = (1.0-pnrrad->FitIntPlanckFunc(nu_low/temp_now));
	      }else{
		frac = pnrrad->IntPlanckFunc(nu_low/temp_now, pnrrad->nu_grid(ifr+1)/temp_now);
	      }
	    }
	    
	    for(int n=0; n<pnrrad->nang; ++n){
	      int ang=ifr*pnrrad->nang+n;
	      pnrrad->ir(k,j,i,ang) = frac * pow(temp_now, 4);//use temp_now^4 if assuming initial trad=tgas
	    }
	  }
     
	}//end rad
	
        if (NSCALARS>0){ //scalar to mark the disk and stream, not used if not compiled with --nscalar=1
	  pscalars->s(0,k,j,i) = phydro->u(IDN,k,j,i) * d0;
	}

      }//end i
      

    }//end j
  }//end k

  return;
}

void Phi_BH_DiskGrav(MeshBlock *pmb, const Real time, const Real dt, const AthenaArray<Real> &prim, const AthenaArray<Real> &prim_scalar, const AthenaArray<Real> &bcc, AthenaArray<Real> &cons, AthenaArray<Real> &cons_scalar){

  //no gravity term added
  if (bh_grav_flag==0 && disk_col_grav_flag==0)
    return;

  if (bh_grav_flag==1 && disk_col_grav_flag==1){
    std::cout<<"Cannot have bh_grav_flag="<<bh_grav_flag<<" and disk_col_grav_flag="<<disk_col_grav_flag<<std::endl;
    std::cout<<"Skipped source term function!!"<<std::endl;
    return;
  }
  
  if (disk_col_grav_flag!=0){
    for (int k=pmb->ks; k<=pmb->ke; k++) {
      for (int j=pmb->js; j<=pmb->je; j++) {
	for (int i=pmb->is; i<=pmb->ie; i++) {
	  Real rho = prim(IDN,k,j,i);

	  Real x = pmb->pcoord->x1v(i);
	  Real y = pmb->pcoord->x2v(j);
	  Real z = pmb->pcoord->x3v(k);

	  Real az = -grav_disk_col * (z - z_disk_col_mid);
	  
	  //force conserving internal energy
	  //current internal energy , not adapt to generalized EoS
	  Real etot_now = cons(IEN,k,j,i);
	  Real ke_now = 0.5*(1.0/cons(IDN,k,j,i))*(SQR(cons(IM1,k,j,i)) + SQR(cons(IM2,k,j,i)) + SQR(cons(IM3,k,j,i)));
	  Real ie_now = etot_now - ke_now;

	  Real im1 = cons(IM1,k,j,i);
	  Real im2 = cons(IM2,k,j,i);
	  Real im3_update = cons(IM3,k,j,i) + dt * rho * az;

	  Real ek_update = 0.5*(1.0/cons(IDN,k,j,i))*(SQR(im1) + SQR(im2) + SQR(im3_update));
	
	  cons(IM3,k,j,i) = im3_update;
	  cons(IEN,k,j,i) = ie_now + ek_update;

	  pmb->ruser_meshblock_data[0](0,k,j,i) = 0.0;
	  pmb->ruser_meshblock_data[0](1,k,j,i) = 0.0;
	  pmb->ruser_meshblock_data[0](2,k,j,i) = az;
	  pmb->ruser_meshblock_data[0](3,k,j,i) = ek_update - ke_now;
	  pmb->ruser_meshblock_data[0](4,k,j,i) = dt;
	  pmb->ruser_meshblock_data[0](5,k,j,i) = rho;
	  
	}
      }
    }
  }//disk_col_grav_flag

  if (bh_grav_flag!=0){
  for (int k=pmb->ks; k<=pmb->ke; k++) {
    for (int j=pmb->js; j<=pmb->je; j++) {
      for (int i=pmb->is; i<=pmb->ie; i++) {
	Real rho = prim(IDN,k,j,i);

	Real x1v = pmb->pcoord->x1v(i);
	Real x2v = pmb->pcoord->x2v(j);
	Real x3v = pmb->pcoord->x3v(k);

	Real x, y, z;
	GetCartCoord(x, y, z, x1v, x2v, x3v);

	Real r = sqrt((x - x_bh) * (x - x_bh)
		      + (y - y_bh) * (y - y_bh)
		      + (z - z_bh) * (z - z_bh));

	// skip excised region 
	if (r < r_excise)
	  continue;

	//acceleration components
	Real ax = - GM_bh / (r * r) * (x - x_bh)/r;
	Real ay = - GM_bh / (r * r) * (y - y_bh)/r;
	Real az_cart = - GM_bh / (r * r) * (z - z_bh)/r;

	//transform back to cylindrical
	Real a_r  = std::cos(x2v) * ax + std::sin(x2v) * ay;
	Real a_ph = -std::sin(x2v) * ax + std::cos(x2v) * ay;
	Real a_z_cyl  = az_cart;
	
	//force conserving internal energy
	//current internal energy , not adapt to generalized EoS
	Real etot_now = cons(IEN,k,j,i);
	Real ke_now = 0.5*(1.0/cons(IDN,k,j,i))*(SQR(cons(IM1,k,j,i)) + SQR(cons(IM2,k,j,i)) + SQR(cons(IM3,k,j,i)));
	Real ie_now = etot_now - ke_now;
	
	Real im1_update = cons(IM1,k,j,i) + dt * rho * a_r;
	Real im2_update = cons(IM2,k,j,i) + dt * rho * a_ph;
	Real im3_update = cons(IM3,k,j,i) + dt * rho * a_z_cyl;
	
	Real ek_update = 0.5*(1.0/cons(IDN,k,j,i))*(SQR(im1_update) + SQR(im2_update) + SQR(im3_update));
	
	cons(IM1,k,j,i) += dt * rho * a_r;
	cons(IM2,k,j,i) += dt * rho * a_ph;
	cons(IM3,k,j,i) += dt * rho * a_z_cyl;
	cons(IEN,k,j,i) = ie_now + ek_update;
	
	//store the added source terms
	pmb->ruser_meshblock_data[0](0,k,j,i) = a_r;
	pmb->ruser_meshblock_data[0](1,k,j,i) = a_ph;
	pmb->ruser_meshblock_data[0](2,k,j,i) = a_z_cyl;
	pmb->ruser_meshblock_data[0](3,k,j,i) = ek_update - ke_now;
	pmb->ruser_meshblock_data[0](4,k,j,i) = dt;
	pmb->ruser_meshblock_data[0](5,k,j,i) = rho;
      }
    }
  }

  }//bh_grav_flag
}



/* boundary functions */

void StreamInjectOuterX2(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh){

  for (int k=kl; k<=ku; ++k) {
    for (int j=1; j<=ngh; ++j) {
      for (int i=il; i<=iu; ++i) {
	
	//get currtent Cartesian coordinates
	Real x_now = pco->x1v(i);
	Real y_now = pco->x2v(ju+j);
	Real z_now = pco->x3v(k);

	//distance to injection point
	Real dis_to_inj = sqrt((x_now - x_inj)*(x_now - x_inj)
			       + (y_now - y_inj)*(y_now - y_inj)
			       + (z_now - z_inj)*(z_now - z_inj)
			       );
	if (dis_to_inj < r_inj_thresh){
	  //printf("xnow:%g, ynow:%g, znow:%g, dis_to_inj:%g, r_inj_thresh:%g\n", x_now, y_now, z_now,  dis_to_inj, r_inj_thresh);
	  Real local_dens = rho_inj * rho_norm;

	  //stream density, if not uniform
	  if (uniform_stream==0){
	    local_dens = local_dens * std::exp( -std::pow(dis_to_inj/h_inj, 2)/2.0 );
	  }

	  prim(IDN,k,ju+j,i) = local_dens;
	  prim(IVX,k,ju+j,i) = vx_inj;
	  prim(IVY,k,ju+j,i) = vy_inj;
	  prim(IVZ,k,ju+j,i) = vz_inj;

	  //printf("local_dens:%g, vx_inj:%g, vy_inj:%g, vz_inj:%g\n", local_dens, vx_inj, vy_inj, vz_inj);
	  
	  if (NON_BAROTROPIC_EOS){
	    prim(IPR,k,ju+j,i) = local_dens * temp_inj;
	  }
	}else{
	  prim(IDN,k,ju+j,i) = prim(IDN,k,ju,i);
	  prim(IVX,k,ju+j,i) = prim(IVX,k,ju,i);
	  prim(IVY,k,ju+j,i) = std::max(0.0, prim(IVY,k,ju,i));
	  prim(IVZ,k,ju+j,i) = prim(IVZ,k,ju,i);
	  if (NON_BAROTROPIC_EOS){
	    prim(IPR,k,ju+j,i) = prim(IPR,k,ju,i); 
	  }
	  
	}//r_inj_thresh
	
      }//i
    }//j
  }//k

}

void StreamInjectOuterX3(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh){

  for (int k=1; k<=ngh; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu; ++i) {
	
	//get currtent Cartesian coordinates
	Real x_now = pco->x1v(i);
	Real y_now = pco->x2v(j);
	Real z_now = pco->x3v(ku+k);

	//distance to injection point
	Real dis_to_inj = sqrt((x_now - x_inj)*(x_now - x_inj)
			       + (y_now - y_inj)*(y_now - y_inj)
			       //+ (z_now - z_inj)*(z_now - z_inj) //only calculate cylindrical distance
			       );
	if (dis_to_inj < r_inj_thresh){
	  //printf("xnow:%g, ynow:%g, znow:%g, dis_to_inj:%g, r_inj_thresh:%g\n", x_now, y_now, z_now,  dis_to_inj, r_inj_thresh);
	  Real local_dens = rho_inj * rho_norm;

	  //stream density, if not uniform
	  if (uniform_stream==0){
	    local_dens = local_dens * std::exp( -std::pow(dis_to_inj/h_inj, 2)/2.0 );
	  }

	  prim(IDN,ku+k,j,i) = local_dens;
	  prim(IVX,ku+k,j,i) = vx_inj;
	  prim(IVY,ku+k,j,i) = vy_inj;
	  prim(IVZ,ku+k,j,i) = vz_inj;

	  //printf("local_dens:%g, vx_inj:%g, vy_inj:%g, vz_inj:%g\n", local_dens, vx_inj, vy_inj, vz_inj);
	  
	  if (NON_BAROTROPIC_EOS){
	    prim(IPR,ku+k,j,i) = local_dens * temp_inj;
	  }
	}else{
	  prim(IDN,ku+k,j,i) = prim(IDN,ku,j,i);
	  prim(IVX,ku+k,j,i) = prim(IVX,ku,j,i);
	  prim(IVY,ku+k,j,i) = prim(IVY,ku,j,i);
	  prim(IVZ,ku+k,j,i) = std::max(0.0, prim(IVZ,ku,j,i));
	  if (NON_BAROTROPIC_EOS){
	    prim(IPR,ku+k,j,i) = prim(IPR,ku,j,i); 
	  }
	  
	}//r_inj_thresh
	
      }//i
    }//j
  }//k

}

void RadOuterX2(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh){

  int &nang = prad->nang; // angles per octant
  int &nfreq = prad->nfreq; // number of frequency bands

  for (int k=ks; k<=ke; ++k) {
  for (int j=1; j<=ngh; ++j) {
  for (int i=is; i<=ie; ++i) {
  for (int ifr=0; ifr<nfreq; ++ifr){
    for(int n=0; n<nang; ++n){
      int ang=ifr*nang+n;
      //if directs outwards: mu_dir>0, inward: mu_dir<0
      //Real mu_dir = prad->mu(1,k,je+j,i,n);
      
      ir(k,je+j,i,ang) = ir(k,je,i,ang);

    }// end n
  }// end ifr
  }}}

  return;

}

void RadOuterX3(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh){

  int &nang = prad->nang; // angles per octant
  int &nfreq = prad->nfreq; // number of frequency bands

  for (int k=1; k<=ngh; ++k) {
  for (int j=js; j<=je; ++j) {
  for (int i=is; i<=ie; ++i) {
  for (int ifr=0; ifr<nfreq; ++ifr){
    for(int n=0; n<nang; ++n){
      int ang=ifr*nang+n;
      //if directs outwards: mu_dir>0, inward: mu_dir<0
      //Real mu_dir = prad->mu(1,k,je+j,i,n);
      
      ir(ke+k,j,i,ang) = ir(ke,j,i,ang);

    }// end n
  }// end ifr
  }}}

  return;

}

void StreamInjectInnerX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh){

  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=1; i<=ngh; ++i) {
	
	//get currtent Cartesian coordinates
	Real x_now = pco->x1v(il-i);
	Real y_now = pco->x2v(j);
	Real z_now = pco->x3v(k);

	//distance to injection point
	Real dis_to_inj = sqrt((x_now - x_inj)*(x_now - x_inj)
			       + (y_now - y_inj)*(y_now - y_inj)
			       + (z_now - z_inj)*(z_now - z_inj)
			       );
	
	if (dis_to_inj < r_inj_thresh){
	  //printf("xnow:%g, ynow:%g, znow:%g, dis_to_inj:%g, r_inj_thresh:%g\n", x_now, y_now, z_now,  dis_to_inj, r_inj_thresh);
	  Real local_dens = rho_inj * rho_norm;

	  //stream density, if not uniform
	  if (uniform_stream==0){
	    local_dens = local_dens * std::exp( -std::pow(dis_to_inj/h_inj, 2)/2.0 );
	  }

	  prim(IDN,k,j,il-i) = local_dens;
	  prim(IVX,k,j,il-i) = vx_inj;
	  prim(IVY,k,j,il-i) = vy_inj;
	  prim(IVZ,k,j,il-i) = vz_inj;
  
	  if (NON_BAROTROPIC_EOS){
	    prim(IPR,k,j,il-i) = local_dens * temp_inj;
	  }
	}else{
	  if (include_disk == false){
	    //no disk, outflow
	    prim(IDN,k,j,il-i) = prim(IDN,k,j,il);
	    prim(IVX,k,j,il-i) = std::min(0.0, prim(IVX,k,j,il));
	    prim(IVY,k,j,il-i) = prim(IVY,k,j,il);
	    prim(IVZ,k,j,il-i) = prim(IVZ,k,j,il);
	    if (NON_BAROTROPIC_EOS){
	      prim(IPR,k,j,il-i) = prim(IPR,k,j,il); 
	    }
	  }else{
	    //with disk, matching boundary rotation is important.
	    //otherwise the shear with distort the density and pressure
	    //quickly. currently still not the best solution.
	    Real x_now = pco->x1v(i);
	    Real y_now = pco->x2v(j);
	    Real z_now = pco->x3v(k);
	    //convert to cylindral coordinate
	    Real rad, phi, z_cyl;
	    GetCylCoord(rad, phi, z_cyl, x_now, y_now, z_now);
	    Real cos_phi = cos(phi);
	    Real sin_phi = sin(phi);

	    Real vel_phi_disk = VelPhiProfileCyl(rad, phi, z_cyl);

	    //consider force disk density and temperature profiles too
	    prim(IDN,k,j,il-i) = prim(IDN,k,j,il);
	    prim(IVX,k,j,il-i) = prim(IVX,k,j,il);
	    prim(IVY,k,j,il-i) = vel_phi_disk;
	    prim(IVZ,k,j,il-i) = prim(IVZ,k,j,il);
	    if (NON_BAROTROPIC_EOS){
	      prim(IPR,k,j,il-i) = prim(IPR,k,j,il); 
	    }
	    
	  }
	  
	}//r_inj_thresh
	
      }//i
    }//j
  }//k

}

void DiskInnerX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh){

  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=1; i<=ngh; ++i) {
	
	//with disk, matching boundary rotation is important.
	//otherwise the shear with distort the density and pressure
	//quickly. currently still not the best solution.
	Real x1_now = pco->x1v(il-i);
	Real x2_now = pco->x2v(j);
	Real x3_now = pco->x3v(k);
	//convert to cylindral coordinate
	Real rad, phi, z_cyl;
	GetCylCoord(rad, phi, z_cyl, x1_now, x2_now, x3_now);
	Real cos_phi = cos(phi);
	Real sin_phi = sin(phi);
	
	Real vel_phi_disk = VelPhiProfileCyl(rad, phi, z_cyl);

	//only apply pressure match for gas in the disk
        Real dens_local = DenProfileCyl(rad, phi, z_cyl);

	//consider force disk density and temperature profiles too
	prim(IDN,k,j,il-i) = prim(IDN,k,j,il);
	prim(IVX,k,j,il-i) = std::min(prim(IVX,k,j,il), 0.0);

	if (dens_local >= bval_match_dfloor_multipy * d_amb){
	  prim(IVY,k,j,il-i) = vel_phi_disk;
	}else{
	  prim(IVY,k,j,il-i) = prim(IVY,k,j,il);
	}

	prim(IVZ,k,j,il-i) = prim(IVZ,k,j,il);
	if (NON_BAROTROPIC_EOS){
	  Real temp_disk = PoverR(rad, phi, z_cyl);
	  Real trad_disk;
	  if (bval_press_match_flag==1){
	    if (dens_local >= bval_match_dfloor_multipy * d_amb){
	      if (solve_init_eq_temp == 1 && (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)){
		//didn't verify yet
		Real temp_eq;
		Real dens_disk_ = std::max(dens_local, d_amb);
		Real coef4_ = pmb->pnrrad->prat / 3.0 / dens_disk_;
		Real const_ = -PoverR(rad, phi, z_cyl);
		int bad_cell_flag = FouthPolyRoot(coef4_, const_, temp_eq);
		if (bad_cell_flag != -1 && !std::isnan(temp_eq)){
		  temp_disk = temp_eq;
		  trad_disk = temp_eq;
		}
	      }//end solve temp
	      prim(IPR,k,j,il-i) = temp_disk * prim(IDN,k,j,il-i); //prim(IPR,k,j,il); 
	    }else{
	      prim(IPR,k,j,il-i) = prim(IPR,k,j,il);
	    }
	  }else{
	    //normal outflow, limit the temperature when having radiation
	    if (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED){
	      Real t_ceiling = pmb->pnrrad->t_ceiling_(k,j,il);
	      prim(IPR,k,j,il-i) = std::min(prim(IPR,k,j,il), prim(IDN,k,j,il-i)*t_ceiling);
	    }else{
	      prim(IPR,k,j,il-i) = prim(IPR,k,j,il);
	    }
	  }
	}

      }//i
    }//j
  }//k

}


void RadInnerX1(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh){

  int &nang = prad->nang; // angles per octant
  int &nfreq = prad->nfreq; // number of frequency bands

  for (int k=ks; k<=ke; ++k) {
  for (int j=js; j<=je; ++j) {
  for (int i=1; i<=ngh; ++i) {
  for (int ifr=0; ifr<nfreq; ++ifr){
    for(int n=0; n<nang; ++n){
      
      int ang=ifr*nang+n;
      if (rad_innerx1_single_dir_flag == 1){
	//single direction intensities
	Real mux = pmb->pnrrad->mu(0,k,j,is,n);
	ir(k,j,is-i,ang) = (mux < 0.0) ? ir(k,j,is,ang) : 0.0;
      }else{
	//simple copy, but limit temperature
	Real t_ceiling = pmb->pnrrad->t_ceiling_(k,j,is);
	Real ir_ceiling = t_ceiling * t_ceiling * t_ceiling * t_ceiling;
	ir(k,j,is-i,ang) = std::min(ir(k,j,is,ang), ir_ceiling);
      }

    }// end n
  }// end ifr
  }}}

  return;

}

void DiskOuterX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
			 Real time, Real dt,
			 int il, int iu, int jl, int ju, int kl, int ku, int ngh){

  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=1; i<=ngh; ++i) {
	
	//with disk, matching boundary rotation is important.
	//otherwise the shear with distort the density and pressure
	//quickly. currently still not the best solution.
	Real x_now = pco->x1v(iu+i);
	Real y_now = pco->x2v(j);
	Real z_now = pco->x3v(k);
	//convert to cylindral coordinate
	Real rad, phi, z_cyl;
	GetCylCoord(rad, phi, z_cyl, x_now, y_now, z_now);
	Real cos_phi = cos(phi);
	Real sin_phi = sin(phi);
	
	Real vel_phi_disk = VelPhiProfileCyl(rad, phi, z_cyl);
        //only apply pressure match for gas in the disk
        Real dens_local = DenProfileCyl(rad, phi, z_cyl);

	//consider force disk density and temperature profiles too
	prim(IDN,k,j,iu+i) = prim(IDN,k,j,iu);
	prim(IVX,k,j,iu+i) = std::max(prim(IVX,k,j,iu), 0.0);
	if (dens_local >= bval_match_dfloor_multipy * d_amb){
	  prim(IVY,k,j,iu+i) = vel_phi_disk;
	}else{
	  prim(IVY,k,j,iu+i) = prim(IVY,k,j,iu);
	}
	prim(IVZ,k,j,iu+i) = prim(IVZ,k,j,iu);
	if (NON_BAROTROPIC_EOS){
	  Real temp_disk = PoverR(rad, phi, z_cyl);
	  Real trad_disk;
          if (bval_press_match_flag==1){
	    if (solve_init_eq_temp == 1 && (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)){
		//didn't verify yet
		Real temp_eq;
		Real dens_disk_ = std::max(dens_local, d_amb);
		Real coef4_ = pmb->pnrrad->prat / 3.0 / dens_disk_;
		Real const_ = -PoverR(rad, phi, z_cyl);
		int bad_cell_flag = FouthPolyRoot(coef4_, const_, temp_eq);
		if (bad_cell_flag != -1 && !std::isnan(temp_eq)){
		  temp_disk = temp_eq;
		  trad_disk = temp_eq;
		}
	      }
            if (dens_local >= bval_match_dfloor_multipy * d_amb){
                prim(IPR,k,j,iu+i) = temp_disk * prim(IDN,k,j,iu+i); //prim(IPR,k,j,il); 
	    }else{
	        prim(IPR,k,j,iu+i) = prim(IPR,k,j,iu);
	    }
          }else{
	    prim(IPR,k,j,iu+i) = prim(IPR,k,j,iu); 
	  }
	}

      }//i
    }//j
  }//k

}


void RadOuterX1(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
	        const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
        	Real time, Real dt, int is, int ie, int js, int je, int ks, int ke, int ngh){

  int &nang = prad->nang; // angles per octant
  int &nfreq = prad->nfreq; // number of frequency bands

  for (int k=ks; k<=ke; ++k) {
  for (int j=js; j<=je; ++j) {
  for (int i=1; i<=ngh; ++i) {
  for (int ifr=0; ifr<nfreq; ++ifr){
    for(int n=0; n<nang; ++n){
      int ang=ifr*nang+n;
      //simple copy
      ir(k,j,ie+i,ang) = ir(k,j,ie,ang);

    }// end n
  }// end ifr
  }}}

  return;

}

void ReflectingInnerX3(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim,FaceField &b,
		       Real time, Real dt,int il, int iu, int jl, int ju, int kl, int ku, int ngh){
  
  for (int k=1; k<=ngh; ++k) {
    for (int j=jl; j<=ju; ++j) {
#pragma omp simd
      for (int i=il; i<=iu; ++i) {
	prim(IDN, kl-k,j,i) = prim(IDN, kl+k-1,j,i);
	if (vx_bval_innerx3==0){
	  prim(IVX, kl-k,j,i) = prim(IVX, kl+k-1,j,i);
	}else{
	  prim(IVX, kl-k,j,i) = vx_bval_innerx3;
	}

	if (vy_bval_innerx3==0){
	  prim(IVY, kl-k,j,i) = prim(IVY, kl+k-1,j,i);
	}else{
	  prim(IVY, kl-k,j,i) = vy_bval_innerx3;
	}
	
	prim(IVZ, kl-k,j,i) = prim(IVZ, kl+k-1,j,i);
	if (NON_BAROTROPIC_EOS){
	  prim(IPR,kl-k,j,i) = prim(IPR, kl+k-1,j,i); 
	}
      }
    }
  }
  
  return;
}

void RadReflectingInnerX3(MeshBlock *pmb, Coordinates *pco, NRRadiation *prad,
			  const AthenaArray<Real> &w, FaceField &b, AthenaArray<Real> &ir,
			  Real time, Real dt, int il, int iu, int jl, int ju, int kl, int ku, int ngh){
  // copy radiation variables into ghost zones,
  // reflect rays along angles with opposite nx

  const int& noct = pmb->pnrrad->noct;
  int n_ang = pmb->pnrrad->nang/noct; // angles per octant
  const int& nfreq = pmb->pnrrad->nfreq; // number of frequency bands

  for (int k=1; k<=ngh; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=il; i<=iu; ++i) {
        for (int ifr=0; ifr<nfreq; ++ifr) {
          AthenaArray<double> &var = ir;
          Real *iri = &var(kl+k-1,j,i,ifr*pmb->pnrrad->nang);
          Real *iro = &var(kl-k,j,i, ifr*pmb->pnrrad->nang);
          CopyIntensityInnerX3(iri, iro, 0, 4, n_ang);
          CopyIntensityInnerX3(iri, iro, 1, 5, n_ang);
          CopyIntensityInnerX3(iri, iro, 2, 6, n_ang);
          CopyIntensityInnerX3(iri, iro, 3, 7, n_ang);
        }
      }
    }
  }
  return;

}

// Temporary function to copy intensity
void CopyIntensityInnerX3(Real *iri, Real *iro, int li, int lo, int n_ang) {
  // here ir is only intensity for each cell and each frequency band
  for (int n=0; n<n_ang; ++n) {
    int angi = li * n_ang + n;
    int ango = lo * n_ang + n;
    iro[angi] = iri[ango];
    iro[ango] = iri[angi];
  }
}

/* utility functions */
void ReadOpacityTable(){
    if (opacity_file!="None" && (NR_RADIATION_ENABLED || IM_RADIATION_ENABLED)){
      
      //load combined opacity
      combine_temp_grid.NewAthenaArray(n_tem);
      combine_rho_grid.NewAthenaArray(n_rho);
      combine_ross_table.NewAthenaArray(n_tem, n_rho);
      combine_planck_table.NewAthenaArray(n_tem, n_rho);
      
      FILE *f_combineopacity;
      
      if ( (f_combineopacity=fopen(opacity_file.c_str(),"r"))==NULL )
	{
	  //printf("Open input file error combined opacity table %s\n", opacity_file.c_str());
	  //return;
	  std::stringstream msg;
	  msg << "FATAL ERROR: Could not open opacity file "<< opacity_file.c_str() << std::endl;
	  ATHENA_ERROR(msg);
	}
      
      //first two lines are n_temp, n_rho
      int buff;
      for(int i=0; i<2; i++){
	fscanf(f_combineopacity,"%d",&(buff));
      }
      
      //load temperature grid
      for(int i=0; i<n_tem; ++i){
	fscanf(f_combineopacity, "%lf", &(combine_temp_grid(i)));
      }
      
      //load density grid
      for(int i=0; i<n_rho; ++i){
	fscanf(f_combineopacity, "%lf", &(combine_rho_grid(i)));
      }
      
      //load grey Rosseland mean opacity
      for (int j=0; j<n_tem; ++j){
	for (int i=0; i<n_rho; ++i){
	  fscanf(f_combineopacity, "%lf", &(combine_ross_table(j, i)));
	}
      }
      
      //load grey Planck mean opacity
      for (int j=0; j<n_tem; ++j){
	for (int i=0; i<n_rho; ++i){
	  fscanf(f_combineopacity, "%lf", &(combine_planck_table(j, i)));
	}
      }
      
      fclose(f_combineopacity);
      
      // printf("testing opacity table\n");
      // Real kappa_p_test, kappa_r_test;
      // combineopacity(1.0e-15, 1.0e6, kappa_r_test, kappa_p_test);
      // printf("interpolated kappa_p:%g, kappa_r:%g\n", kappa_p_test, kappa_r_test);
    }

}

void FreeFreeOpacity(MeshBlock *pmb, AthenaArray<Real> &prim){

  NRRadiation *pnrrad=pmb->pnrrad;
  int ks=pmb->ks, ke=pmb->ke, js=pmb->js, je=pmb->je, is=pmb->is, ie=pmb->ie;
  //int kl=pmb->kl, ku=pmb->ku, js=pmb->jl, je=pmb->ju, is=pmb->il, ie=pmb->iu;
  int il = is - NGHOST;
  int iu = ie + NGHOST;
  int jl=js, ju=je;
  int kl=ks, ku=ke;
  if (pmb->pmy_mesh->f2){
    jl = js - NGHOST;
    ju = je + NGHOST;
  }
  if (pmb->pmy_mesh->f3){
    kl = ks - NGHOST;
    ku = ke + NGHOST;
  }

  //printf("kappaes:%g\n", kappa_es);
  for (int k=kl; k<=ku; k++){
    for (int j=jl; j<=ju; j++){
      for (int i=il; i<=iu; i++){
	
	Real rho = prim(IDN,k,j,i);
	Real temp = prim(IPR,k,j,i)/prim(IDN,k,j,i); //std::max(prim(IPR,k,j,i)/prim(IDN,k,j,i), tfloor);
	Real rho_cgs = rho*rho_unit;
	Real temp_cgs = temp*temp_unit;
	Real kappa_unit = 1.0 / rho_unit / l_unit;
	
	Real kappa_s, kappa_ross, kappa_planck;
	kappa_ross = kappa_ff_ross(temp, rho);
	kappa_planck = kappa_ff_planck(temp, rho);

	// electron scattering opacity, hard coded for now
	kappa_s = kappa_es;
	if (temp_cgs < t_ion_cgs)
	    kappa_s = 1.0e-12;
	Real T_dust = 4.0e3;//where roughly opacity rises again due to dust, what to do for this?
	
	pnrrad->sigma_s(k,j,i,0) = rho * (kappa_s / kappa_unit); //scatter
	pnrrad->sigma_a(k,j,i,0) = rho * (kappa_ross / kappa_unit); //rosseland mean
	pnrrad->sigma_pe(k,j,i,0) = rho * (kappa_planck / kappa_unit); //planck mean
	pnrrad->sigma_p(k,j,i,0) = rho * (kappa_planck / kappa_unit);//planck mean
      
      }//end i
    }//end j
  }//end k

}

//planck mean free free absorption
Real kappa_ff_planck(Real temp, Real rho){
  Real rho_cgs = rho*rho_unit;
  Real temp_cgs =  temp*temp_unit;
  Real kappa_cgs = 2.86e-5*(rho_cgs/1.0e-8)*pow(temp_cgs/1.0e6, -3.5);

  return kappa_cgs;
}

//rosseland mean free free absorption
Real kappa_ff_ross(Real temp, Real rho){
  Real rho_cgs = rho*rho_unit;
  Real temp_cgs =  temp*temp_unit;
  Real kappa_cgs = 7.73e-7*(rho_cgs/1.0e-8)*pow(temp_cgs/1.0e6, -3.5);

  return kappa_cgs;
}

void GetCombineOpacity(MeshBlock *pmb, AthenaArray<Real> &prim){

  NRRadiation *pnrrad=pmb->pnrrad;
  int ks=pmb->ks, ke=pmb->ke, js=pmb->js, je=pmb->je, is=pmb->is, ie=pmb->ie;
  //int kl=pmb->kl, ku=pmb->ku, js=pmb->jl, je=pmb->ju, is=pmb->il, ie=pmb->iu;
  int il = is - NGHOST;
  int iu = ie + NGHOST;
  int jl=js, ju=je;
  int kl=ks, ku=ke;
  //ONE-DIMENSIONAL ONLY!
  if (pmb->pmy_mesh->f2){
    jl = js - NGHOST;
    ju = je + NGHOST;
  }
  if (pmb->pmy_mesh->f3){
    kl = ks - NGHOST;
    ku = ke + NGHOST;
  }

  // electron scattering opacity
  Real kappas = 0.2 * (1.0 + 0.6);
  Real kappa_sct_ross = 0.0;
  Real kappa_ross = 0.0;
  Real T_ion = 1.0e4;//ionization temperature, below which assuming kappa_scatter=0
  Real T_llim = 1.0e4;//lower lim of TOPs data, temperature at which switch Combined opacity grey opacity including dust
  Real T_dust = 4.0e3;//where roughly opacity rises again due to dust, what to do for this?
  
  for (int k=kl; k<=ku; k++){
    for (int j=jl; j<=ju; j++){
      for (int i=il; i<=iu; i++){
	Real rho = prim(IDN,k,j,i);
	Real temp = prim(IPR,k,j,i)/prim(IDN,k,j,i); //std::max(prim(IPR,k,j,i)/prim(IDN,k,j,i), tfloor);
	Real rho_cgs = rho*rho_unit;
	Real temp_cgs = temp*temp_unit;
  
	Real kappa_s, kappa_ross, kappa_planck;
	combineopacity(rho_cgs, temp_cgs, kappa_sct_ross, kappa_planck);
  
	if(kappa_sct_ross < kappa_es){
	  if(temp < T_ion/temp_unit){
	    kappa_ross = kappa_sct_ross;
	    kappa_s = 0.0;
	  }else{
	    kappa_ross = 0.0;
	    kappa_s = kappa_sct_ross;
	  }
	}else{
	  kappa_ross = kappa_sct_ross - kappa_es;
	  kappa_s = kappa_es;
	}

	//one frequency
	pnrrad->sigma_s(k,j,i,0) = kappa_s * rho * rho_unit * l_unit; //scatter
	pnrrad->sigma_a(k,j,i,0) = kappa_ross * rho * rho_unit * l_unit; //rosseland mean
	pnrrad->sigma_pe(k,j,i,0) = kappa_planck * rho * rho_unit * l_unit; //planck mean
	pnrrad->sigma_p(k,j,i,0) = kappa_planck * rho * rho_unit * l_unit;//planck mean
      
      }//end i
    }//end j
  }//end k

}

void combineopacity(const Real rho, const Real tgas, Real &kappa_ross, Real &kappa_planck){

  //STEP1: find index of temperature and density range
  //index searching segment in rho grid
  int nrho1 = 0;
  int nrho2 = 0;

  while(( rho > combine_rho_grid(nrho2)) && (nrho2 < n_rho-1)){
    nrho1 = nrho2;
    nrho2++;
  }
  //if hits the end of table, set two index equal
  if(nrho2==n_rho-1 && (rho > combine_rho_grid(nrho2))){
    nrho1=nrho2;
  }


  //index searching segments in temperature grid
  int nt1 = 0;
  int nt2 = 0;
  while((tgas > combine_temp_grid(nt2)) && (nt2 < n_tem-1)){
    nt1 = nt2;
    nt2++;
  }
  //if hits the end of table, set two index equal
  if(nt2==n_tem-1 && (tgas > combine_temp_grid(nt2))){
    nt1=nt2;
  }

  //STEP2: read the templated opacities, get ready for interpolation
  
  Real kappa_t1_rho1_gray=combine_ross_table(nt1,nrho1);
  Real kappa_t1_rho2_gray=combine_ross_table(nt1,nrho2);
  Real kappa_t2_rho1_gray=combine_ross_table(nt2,nrho1);
  Real kappa_t2_rho2_gray=combine_ross_table(nt2,nrho2);

  Real planck_t1_rho1_gray=combine_planck_table(nt1,nrho1);
  Real planck_t1_rho2_gray=combine_planck_table(nt1,nrho2);
  Real planck_t2_rho1_gray=combine_planck_table(nt2,nrho1);
  Real planck_t2_rho2_gray=combine_planck_table(nt2,nrho2);

  //in the case the temperature is out of range, extrapolate planck mean opacity by T^-3.5
  Real logt = log10(tgas);
  Real logtlim_table = log10(combine_temp_grid(n_tem-1));
  if(nt2 == n_tem-1 && (logt > logtlim_table)){
    Real scaling = pow(10.0, -3.5*(logt - logtlim_table));
    planck_t1_rho1_gray *= scaling;
    planck_t1_rho2_gray *= scaling;
    planck_t2_rho1_gray *= scaling;
    planck_t2_rho2_gray *= scaling;
  }

  //Note that if density is below the tabulated value, will use the lowest temperature in table

  Real rho_1 = combine_rho_grid(nrho1);
  Real rho_2 = combine_rho_grid(nrho2);

  Real t_1 = combine_temp_grid(nt1);
  Real t_2 = combine_temp_grid(nt2);

  //printf("rho1:%g, rho2:%g, t1:%g, t2:%g\n", rho_1, rho_2, t_1, t_2);

  //SPEP 3: Rossland opacity interpolation
  if (nrho1 == nrho2){ //if density both on lower or upper end of table 
    if (nt1 == nt2){ //if temperature also on lower or upper end of table
      kappa_ross = kappa_t1_rho1_gray; //use the only value, don't interpolate
    }else{ //interpolate only on temperature
      kappa_ross = kappa_t1_rho1_gray + (kappa_t2_rho1_gray - kappa_t1_rho1_gray) 
            * (tgas - t_1)/(t_2 - t_1);
    }
  }else{ //if two densitites are different
    if(nt1 == nt2){ //if temperature index are the same, only interpolate density
      kappa_ross = kappa_t1_rho1_gray + (kappa_t1_rho2_gray - kappa_t1_rho1_gray) 
                                * (rho - rho_1)/(rho_2 - rho_1);
    }else{ //interpolate both density and temperature

      kappa_ross = kappa_t1_rho1_gray * (t_2 - tgas) * (rho_2 - rho)  
                           /((t_2 - t_1) * (rho_2 - rho_1))
           + kappa_t2_rho1_gray * (tgas - t_1) * (rho_2 - rho)
                                /((t_2 - t_1) * (rho_2 - rho_1))
           + kappa_t1_rho2_gray * (t_2 - tgas) * (rho - rho_1)
                                /((t_2 - t_1) * (rho_2 - rho_1))
           + kappa_t2_rho2_gray * (tgas - t_1) * (rho - rho_1)
                     /((t_2 - t_1) * (rho_2 - rho_1));
    }
  }

  //STEP4: Planck opacity interpolation
    if (nrho1 == nrho2){ //if density both on lower or upper end of table 
      if (nt1 == nt2){ //if temperature also on lower or upper end of table
        kappa_planck = planck_t1_rho1_gray;
      }else{ //interpolate only on temperature
        kappa_planck = planck_t1_rho1_gray + (planck_t2_rho1_gray - planck_t1_rho1_gray)
               *(tgas - t_1)/(t_2 - t_1);
      }
    }else{//if two densitites are different
      if (nt1 == nt2){
        kappa_planck = planck_t1_rho1_gray + (planck_t1_rho2_gray - planck_t1_rho1_gray)
               *(rho - rho_1)/(rho_2 - rho_1);
      }else{ //interpolate both density and temperature
        kappa_planck = planck_t1_rho1_gray * (t_2 - tgas) * (rho_2 - rho)
                                /((t_2 - t_1) * (rho_2 - rho_1))
              + planck_t2_rho1_gray * (tgas - t_1) * (rho_2 - rho)
                                /((t_2 - t_1) * (rho_2 - rho_1))
              + planck_t1_rho2_gray * (t_2 - tgas) * (rho - rho_1)
                                /((t_2 - t_1) * (rho_2 - rho_1))
              + planck_t2_rho2_gray * (tgas - t_1) * (rho - rho_1)
                                /((t_2 - t_1) * (rho_2 - rho_1));
      }
    }
}

/* end utility functions */


/* user history outputs: integrate mass, kinetic energy and radiation flux
   times face area over each of the six boundary faces of the meshblock */

Real massflux_ix1(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x1flux = pmb->phydro->flux[X1DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	massflux += pmb->pcoord->GetFace1Area(k,j,is)*x1flux(IDN,k,j,is);//x1flux(IDN) is the density flux
      }
    }
  }
  x1flux.DeleteAthenaArray();

  return massflux;
}

Real massflux_ox1(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x1flux = pmb->phydro->flux[X1DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	massflux += pmb->pcoord->GetFace1Area(k,j,ie+1)*x1flux(IDN,k,j,ie+1);
      }
    }
  }
  x1flux.DeleteAthenaArray();

  return massflux;
}

Real massflux_ix2(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x2flux = pmb->phydro->flux[X2DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	massflux += pmb->pcoord->GetFace2Area(k,js,i)*x2flux(IDN,k,js,i);
      }
    }
  }
  x2flux.DeleteAthenaArray();

  return massflux;
}

Real massflux_ox2(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x2flux = pmb->phydro->flux[X2DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	massflux += pmb->pcoord->GetFace2Area(k,je+1,i)*x2flux(IDN,k,je+1,i);
      }
    }
  }
  x2flux.DeleteAthenaArray();

  return massflux;
}

Real massflux_ix3(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x3flux = pmb->phydro->flux[X3DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	massflux += pmb->pcoord->GetFace3Area(ks,j,i)*x3flux(IDN,ks,j,i);
      }
    }
  }
  x3flux.DeleteAthenaArray();

  return massflux;
}

Real massflux_ox3(MeshBlock *pmb, int iout){
  Real massflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x3flux = pmb->phydro->flux[X3DIR];
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	massflux += pmb->pcoord->GetFace3Area(ke+1,j,i)*x3flux(IDN,ke+1,j,i);
      }
    }
  }
  x3flux.DeleteAthenaArray();

  return massflux;
}

Real keflux_ix1(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x1flux = pmb->phydro->flux[X1DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	Real vsq = SQR(w(IVX,k,j,is)) + SQR(w(IVY,k,j,is)) + SQR(w(IVZ,k,j,is));
	keflux += 0.5*vsq*pmb->pcoord->GetFace1Area(k,j,is)*x1flux(IDN,k,j,is);//0.5 v^2 times mass flux
      }
    }
  }
  x1flux.DeleteAthenaArray();

  return keflux;
}

Real keflux_ox1(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x1flux = pmb->phydro->flux[X1DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	Real vsq = SQR(w(IVX,k,j,ie)) + SQR(w(IVY,k,j,ie)) + SQR(w(IVZ,k,j,ie));
	keflux += 0.5*vsq*pmb->pcoord->GetFace1Area(k,j,ie+1)*x1flux(IDN,k,j,ie+1);
      }
    }
  }
  x1flux.DeleteAthenaArray();

  return keflux;
}

Real keflux_ix2(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x2flux = pmb->phydro->flux[X2DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	Real vsq = SQR(w(IVX,k,js,i)) + SQR(w(IVY,k,js,i)) + SQR(w(IVZ,k,js,i));
	keflux += 0.5*vsq*pmb->pcoord->GetFace2Area(k,js,i)*x2flux(IDN,k,js,i);
      }
    }
  }
  x2flux.DeleteAthenaArray();

  return keflux;
}

Real keflux_ox2(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x2flux = pmb->phydro->flux[X2DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	Real vsq = SQR(w(IVX,k,je,i)) + SQR(w(IVY,k,je,i)) + SQR(w(IVZ,k,je,i));
	keflux += 0.5*vsq*pmb->pcoord->GetFace2Area(k,je+1,i)*x2flux(IDN,k,je+1,i);
      }
    }
  }
  x2flux.DeleteAthenaArray();

  return keflux;
}

Real keflux_ix3(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x3flux = pmb->phydro->flux[X3DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	Real vsq = SQR(w(IVX,ks,j,i)) + SQR(w(IVY,ks,j,i)) + SQR(w(IVZ,ks,j,i));
	keflux += 0.5*vsq*pmb->pcoord->GetFace3Area(ks,j,i)*x3flux(IDN,ks,j,i);
      }
    }
  }
  x3flux.DeleteAthenaArray();

  return keflux;
}

Real keflux_ox3(MeshBlock *pmb, int iout){
  Real keflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  AthenaArray<Real> x3flux = pmb->phydro->flux[X3DIR];
  AthenaArray<Real> &w = pmb->phydro->w;
  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	Real vsq = SQR(w(IVX,ke,j,i)) + SQR(w(IVY,ke,j,i)) + SQR(w(IVZ,ke,j,i));
	keflux += 0.5*vsq*pmb->pcoord->GetFace3Area(ke+1,j,i)*x3flux(IDN,ke+1,j,i);
      }
    }
  }
  x3flux.DeleteAthenaArray();

  return keflux;
}

Real radflux_ix1(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	radflux += pmb->pcoord->GetFace1Area(k,j,is)*pmb->pnrrad->rad_mom(IFR1,k,j,is);//Fr1 lab frame at the boundary cell
      }
    }
  }

  return radflux;
}

Real radflux_ox1(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x1)){
    for (int k=ks; k<=ke; k++){
      for (int j=js; j<=je; j++){
	radflux += pmb->pcoord->GetFace1Area(k,j,ie+1)*pmb->pnrrad->rad_mom(IFR1,k,j,ie);
      }
    }
  }

  return radflux;
}

Real radflux_ix2(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	radflux += pmb->pcoord->GetFace2Area(k,js,i)*pmb->pnrrad->rad_mom(IFR2,k,js,i);//Fr2 lab frame
      }
    }
  }

  return radflux;
}

Real radflux_ox2(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x2)){
    for (int k=ks; k<=ke; k++){
      for (int i=is; i<=ie; i++){
	radflux += pmb->pcoord->GetFace2Area(k,je+1,i)*pmb->pnrrad->rad_mom(IFR2,k,je,i);
      }
    }
  }

  return radflux;
}

Real radflux_ix3(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::inner_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	radflux += pmb->pcoord->GetFace3Area(ks,j,i)*pmb->pnrrad->rad_mom(IFR3,ks,j,i);//Fr3 lab frame
      }
    }
  }

  return radflux;
}

Real radflux_ox3(MeshBlock *pmb, int iout){
  Real radflux = 0.0;
  int is=pmb->is, ie=pmb->ie, js=pmb->js, je=pmb->je, ks=pmb->ks, ke=pmb->ke;

  if (pmb->pbval->get_apply_bndry_fn_flag(BoundaryFace::outer_x3)){
    for (int j=js; j<=je; j++){
      for (int i=is; i<=ie; i++){
	radflux += pmb->pcoord->GetFace3Area(ke+1,j,i)*pmb->pnrrad->rad_mom(IFR3,ke,j,i);
      }
    }
  }

  return radflux;
}

namespace {
//----------------------------------------------------------------------------------------
//! transform Cartesian to cylindrical coordinate
void GetCylCoord(Real &rad, Real &phi, Real &z_cyl, Real x1v, Real x2v, Real x3v) {
  if (std::strcmp(COORDINATE_SYSTEM, "cylindrical") == 0) {
    rad=x1v;
    phi=x2v;
    z_cyl=x3v;
  } else if (std::strcmp(COORDINATE_SYSTEM, "spherical_polar") == 0) {
    rad=std::abs(x1v*std::sin(x2v));
    phi=x3v;
    z_cyl=x1v*std::cos(x2v);
  } else if (std::strcmp(COORDINATE_SYSTEM, "cartesian") == 0){
    rad = std::sqrt(x1v*x1v + x2v*x2v);
    phi = std::atan2(x2v, x1v);
    z_cyl = x3v;
  }
  return;
}

//----------------------------------------------------------------------------------------
//! transform cylindrical to Cartesian coordinate
void GetCartCoord(Real &x, Real &y, Real &z_cart, Real x1v, Real x2v, Real x3v) {
  if (std::strcmp(COORDINATE_SYSTEM, "cylindrical") == 0) {
    x = x1v * std::cos(x2v);
    y = x1v * std::sin(x2v);
    z_cart = x3v;
  } else if (std::strcmp(COORDINATE_SYSTEM, "spherical_polar") == 0) {
    x = x1v * std::sin(x2v) * std::cos(x3v);
    y = x1v * std::sin(x2v) * std::sin(x3v);
    z_cart = x1v * std::cos(x2v);
  } else if (std::strcmp(COORDINATE_SYSTEM, "cartesian") == 0){
    x = x1v;
    y = x2v;
    z_cart = x3v;
  }
  return;
}

//----------------------------------------------------------------------------------------
//! computes density in cylindrical coordinates

Real DenProfileCyl(const Real rad, const Real phi, const Real z) {
  Real den;
  Real cs2 = cs2_r0;
  if (NON_BAROTROPIC_EOS) cs2 = PoverR(rad, phi, z);
  Real denmid = rho0 * std::pow(rad/r0,dslope);
  Real dentem = denmid * std::exp(gm0/cs2 * (1./std::sqrt(SQR(rad)+SQR(z))-1./rad));
  den = dentem;
  return std::max(den, dfloor);
}

//----------------------------------------------------------------------------------------
//! computes pressure/density in cylindrical coordinates

Real PoverR(const Real rad, const Real phi, const Real z) {
  Real poverr;
  poverr = cs2_r0 * std::pow(rad/r0, cs2_slope);
  return poverr;
}

//----------------------------------------------------------------------------------------
//! computes rotational velocity in cylindrical coordinates

Real VelPhiProfileCyl(const Real rad, const Real phi, const Real z) {
  
  Real cs2 = PoverR(rad, phi, z);
  Real vel = (dslope + cs2_slope) * cs2/(gm0/rad) + (1.0 + cs2_slope)
             - cs2_slope * rad/std::sqrt(rad*rad+z*z);
  Real velphi = std::sqrt(gm0/rad)*std::sqrt(vel);// - rad*Omega0;
  return velphi;
}
} // namespace

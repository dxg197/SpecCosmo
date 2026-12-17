/*@@ Calculates Phase Transitions @@*/

#include "cctk.h"
#include "cctk_Parameters.h"
#include "cctk_Arguments.h"
#include "cctk_Functions.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h> 
#include <time.h>

/* Portable pseudo-random numbers in [-0.5, 0.5) (splitmix64): the same on every platform and
   compiler. The velocity field used rand() (different on macOS and glibc) seeded from the 19th
   digit of x^(1/3), which changed with every rounding of the expanding coordinates, so each call
   drew a new realisation. Now the seeds are the periodic global grid indices. */
static double unit_hash(unsigned long long v)
{
  unsigned long long z = v + 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z = z ^ (z >> 31);
  return (double)(z >> 11) * (1.0 / 9007199254740992.0) - 0.5;
}

/* share of the window [lo, hi] in ln a covered by the step from a0 to a1 */
static double window_share(double a0, double a1, double lo, double hi)
{
  const double l = fmax(a0, lo), h = fmin(a1, hi);
  return (h > l && hi > lo) ? log(h / l) / log(hi / lo) : 0.0;
}

#define pi 3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068
#define Speed_Light 2.99792458e8 
#define Meter 3.33564095198e-9
#define Second 1.0

void Transition(CCTK_ARGUMENTS);
void Add_Velocity(CCTK_ARGUMENTS, CCTK_REAL vv_add, CCTK_REAL aa_norm, CCTK_INT phase_seed);


/* Phase transitions, once per time step at PRESTEP: the previous step's end state is then on time
   level 1 and the analysis scalars (scale factor, H, age) belong to it.
   A transition lasts from a = X_scale to X_final = X_scale*sqrt(1 + trans_time_X/(H t)), fixed when
   the window is entered (trans_time_X Hubble times; in the radiation era sqrt(1 + 2 trans_time_X)).
   Each step injects the share of the window, in ln a, that it covered, so the total velocity added
   is maxvel_X however many steps land in the window. The full maxvel_X used to be added at every
   right-hand-side evaluation inside the window (30 times at EW, 6 or 12 at QCD in the historic 64^3
   runs), so the total depended on the step size. The scale factor of the last injection and the
   window ends are grid scalars (transition_state), so a run restarted from a checkpoint continues
   the same sequence; 0 means not set yet (storage starts zeroed). */

void Transition(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

if (calc_transition) {

    CCTK_REAL *const a_last = trans_a_last, *const EW_final = trans_EW_final, *const QCD_final = trans_QCD_final;
    CCTK_INT handle,ierr;
    CCTK_REAL aa_norm, scale_factor, Hubble, time, share;

  	handle = CCTK_ReductionHandle("average");
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &scale_factor, 1, CCTK_VarIndex("MHD_Analysis::scale_output"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &Hubble, 1, CCTK_VarIndex("MHD_Analysis::HH_out_avg"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &time, 1, CCTK_VarIndex("MHD_Analysis::univ_age"));

	if (!(scale_factor > 0.0) || !(time > 0.0) || !(Hubble > 0.0)) return; /* no analysis yet */

	Hubble = Hubble/3.085678e19;

	aa_norm = scale_factor/aa;
	if (aa_norm == 0.0) {
		aa_norm = 1.0;
	}

	if (*a_last <= 0.0 || *a_last > scale_factor) *a_last = scale_factor; /* first call or restart */

	if ((scale_factor >= EW_scale) && (time < 1.0)) {
		if (*EW_final == 0.0) *EW_final = EW_scale*pow((time + trans_time_EW/Hubble)/time,0.5);
		if (CCTK_Equals(Biermann_mode,"none")) {
			ierr = CCTK_ParameterSet("Biermann_mode", "SpecGRMHD", "EW");
		}
		share = window_share(*a_last, scale_factor, EW_scale, *EW_final);
		if (share > 0.0) {
			Add_Velocity(CCTK_PASS_CTOC, maxvel_EW*share, aa_norm, 1111);
			printf("EW Transition: %.4f of the injection (a = %.6e, window %.6e - %.6e)\n", share, scale_factor, EW_scale, *EW_final);
		}
	}

	if ((scale_factor >= QCD_scale) && (time < 1.0)) {
		if (*QCD_final == 0.0) *QCD_final = QCD_scale*pow((time + trans_time_QCD/Hubble)/time,0.5);
		if (CCTK_Equals(Biermann_mode,"none") || CCTK_Equals(Biermann_mode,"EW")) {
			ierr = CCTK_ParameterSet("Biermann_mode", "SpecGRMHD", "QCD");
			ierr = CCTK_ParameterSet("eps_cof", "mhd_init", "30.875");
		}
		share = window_share(*a_last, scale_factor, QCD_scale, *QCD_final);
		if (share > 0.0) {
			Add_Velocity(CCTK_PASS_CTOC, maxvel_QCD*share, aa_norm, 292929);
			printf("QCD Transition: %.4f of the injection (a = %.6e, window %.6e - %.6e)\n", share, scale_factor, QCD_scale, *QCD_final);
		}
	}

	if ((scale_factor > Nuc_scale) && (CCTK_Equals(Biermann_mode,"QCD")) && (time < 1000.0)) {
		ierr = CCTK_ParameterSet("Biermann_mode", "SpecGRMHD", "Nuc");
		//ierr = CCTK_ParameterSet("gam", "SpecGRMHD", "1.66666666666666666666667");
		ierr = CCTK_ParameterSet("eps_cof", "mhd_init", "1.68");
		printf("Primoridal Nucleosynthesis \n");
	}

	*a_last = scale_factor;
}

}

void Add_Velocity(CCTK_ARGUMENTS, CCTK_REAL vv_add, CCTK_REAL aa_norm, CCTK_INT phase_seed)
{
	DECLARE_CCTK_ARGUMENTS;
  	DECLARE_CCTK_PARAMETERS;
  
/*  Declare local variables */

  	CCTK_INT i,j,k,m,n,p,four,handle,ierr,kx;
  	CCTK_INT istart,jstart,kstart,iend,jend,kend;
  	CCTK_INT sizex, sizey, sizez,index;
  	CCTK_INT npoints,nghost,freq_max;
  	CCTK_REAL xmin, xmax, ymin, ymax, zmin, zmax;
  	CCTK_REAL lx,ly,lz,wcx,wcy,wcz,vel,phi0[10];
  	CCTK_REAL maxk3,uu4[4],uu3[4],igg[4][4],gg[4][4];
  	CCTK_REAL lapse, shift[4],conf,uu2;
  	CCTK_REAL beta[4],omega,shift2,w0,phase[10];
  	CCTK_REAL ghostx,ghosty,ghostz,vv3[4],rand1,rand2,rx,ry,rz;
  	CCTK_REAL Tmunu[4][4], SS[4], HH_geo, hubble1, golden;
  	 	
  	istart = 0;
	jstart = 0;
	kstart = 0;	
	iend   = cctk_lsh[0];
	jend   = cctk_lsh[1];
	kend   = cctk_lsh[2];
	
	/*handle = CCTK_ReductionHandle("maximum");
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &xmax, 1, CCTK_VarIndex("grid::x"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &ymax, 1, CCTK_VarIndex("grid::y"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &zmax, 1, CCTK_VarIndex("grid::z"));
	
	handle = CCTK_ReductionHandle("minimum");
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &xmin, 1, CCTK_VarIndex("grid::x"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &ymin, 1, CCTK_VarIndex("grid::y"));
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &zmin, 1, CCTK_VarIndex("grid::z"));*/
	
	handle = CCTK_ReductionHandle("average");
	ierr = CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, &hubble1, 1, CCTK_VarIndex("MHD_Analysis::HH_out_avg"));

    //xmin = xmin0 + 0.5*CCTK_DELTA_SPACE(0)*(2*cctk_nghostzones[0]-1);
    //xmax = xmax0 - 0.5*CCTK_DELTA_SPACE(0)*(2*cctk_nghostzones[0]-1);
    lx = (cctk_gsh[0] - 2*cctk_nghostzones[0])*CCTK_DELTA_SPACE(0)/aa_norm; /* comoving periodic length N*dx/a (xmax0 - xmin0 includes the ghost zones) */ 
    
	//ymin = ymin0 + 0.5*CCTK_DELTA_SPACE(1)*(2*cctk_nghostzones[1]-1);
    //ymax = ymax0 - 0.5*CCTK_DELTA_SPACE(1)*(2*cctk_nghostzones[1]-1);
    ly = (cctk_gsh[1] - 2*cctk_nghostzones[1])*CCTK_DELTA_SPACE(1)/aa_norm; /* comoving periodic length N*dx/a (xmax0 - xmin0 includes the ghost zones) */ 
    
	//zmin = zmin0 + 0.5*CCTK_DELTA_SPACE(2)*(2*cctk_nghostzones[2]-1);
    //zmax = zmax0 - 0.5*CCTK_DELTA_SPACE(2)*(2*cctk_nghostzones[2]-1);
    lz = (cctk_gsh[2] - 2*cctk_nghostzones[2])*CCTK_DELTA_SPACE(2)/aa_norm; /* comoving periodic length N*dx/a (xmax0 - xmin0 includes the ghost zones) */  

    wcx = 2.0*pi/(lx*Meter);
    wcy = 2.0*pi/(ly*Meter);
    wcz = 2.0*pi/(lz*Meter);
    
    sizex = cctk_gsh[0];
    sizey = cctk_gsh[1];
    sizez = cctk_gsh[2];
    
    ghostx = cctk_nghostzones[0];
    ghosty = cctk_nghostzones[1];
    ghostz = cctk_nghostzones[2];
    
    maxk3 = 0.0;
    
    npoints = fmax(sizex,fmax(sizey,sizez));
    
    nghost = fmin(ghostx,fmin(ghosty,ghostz));
    
    HH_geo = hubble1/(Second*3.086e19);
  
    freq_max = (npoints - 2.0*nghost)/4;

    /* Fixed physical cutoff (Dec 2026): with all grid modes, a finer grid adds shorter-wavelength
       kicks that shock and heat at the grid scale, so dT/T grew with N (velocity-only dT 3.51,
       4.16, 5.53e-5 at 32, 64, 128^3). velocity_freq_max keeps the kicks to modes n <= it, the
       same wavelengths (box/n) at every resolution. 0 keeps the old behaviour. */
    if (velocity_freq_max > 0 && velocity_freq_max < freq_max) freq_max = velocity_freq_max;
    
    golden = 2.39996;
    
    /* rms normalisation (Dec 2026): vv_add is the rms speed |u| of the added field at every
       resolution. Each component is 3 planes x freq_max cosine modes of amplitude vel*a_k, so
       rms |u| = vel*sqrt(4.5*sum a_k^2). (Before, vel = vv_add/(sqrt(2)*sum a_k), the peak, so
       the kinetic energy fell as 1/freq_max = 4/N.) */
    for (kx = 1; kx <= freq_max; kx++) {
    	maxk3 += pow((kx*(wcx+wcy+wcz)/(3.0*HH_geo)),2.0*velocity_spec);
    }
    maxk3 = sqrt(4.5*maxk3);
    if (maxk3 <= 0.0) maxk3 = 1.0;

    vel = vv_add/maxk3;
    
   for(m = 0; m < 10; m++) {
   	phi0[m] = 0.0;
   }
   
   /* the phases depend only on the transition (1111 EW, 292929 QCD, the seeds rand() used) */
   for(i=0; i<10; i++) {
    	phase[i] = unit_hash((unsigned long long)phase_seed*16ULL + (unsigned long long)i);
    	//printf("phase = %e \n",phase[i]);
   }
   
   if (vel != 0.0 ){
   
   for(k=kstart; k < kend; k++)
	{
		for(j=jstart; j < jend; j++)
		{
			for(i=istart; i < iend; i++)
			{
			index = CCTK_GFINDEX3D( cctkGH, i, j, k );
			
			for(m=0; m < 4; m++) {
  	 			uu4[m] = 0.0;
  	 			uu3[m] = 0.0;
  	 			SS[m] = 0.0;
			}
			
			lapse = alpha_p[index];
			{ /* periodic global indices: ghost points get the values of their periodic images */
			  const int nx = cctk_gsh[0] - 2*cctk_nghostzones[0], ny = cctk_gsh[1] - 2*cctk_nghostzones[1], nz = cctk_gsh[2] - 2*cctk_nghostzones[2];
			  const int ix = (((cctk_lbnd[0] + i - cctk_nghostzones[0]) % nx) + nx) % nx;
			  const int iy = (((cctk_lbnd[1] + j - cctk_nghostzones[1]) % ny) + ny) % ny;
			  const int iz = (((cctk_lbnd[2] + k - cctk_nghostzones[2]) % nz) + nz) % nz;
			  rx = unit_hash(0x100000ULL + (unsigned long long)ix);
			  ry = unit_hash(0x200000ULL + (unsigned long long)iy);
			  rz = unit_hash(0x300000ULL + (unsigned long long)iz);
			}
			
	if (random) {
		srand(time(NULL));
		uu4[1] = 2.0*vel*((rand() % 1000000000)/1000000000.0 - 0.5);
    	uu4[2] = 2.0*vel*((rand() % 1000000000)/1000000000.0 - 0.5);
    	uu4[3] = 2.0*vel*((rand() % 1000000000)/1000000000.0 - 0.5);
	}
    
   
    	rand1 = rx; rand2 = ry;
    
   for(n = 1; n <= freq_max; n++) { 
    
    	w0 = n*wcz;
    	phi0[1] = (w0*(z[index]/aa_norm+lz*(phase[1]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[2] = (w0*(z[index]/aa_norm+lz*(phase[2]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[3] = (w0*(z[index]/aa_norm+lz*(phase[3]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	
    	if (!random) { 
    		uu4[1] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[1]);
    		uu4[2] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[2]); 
    		uu4[3] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[3]);
    	}
    
    }
    
    
    	rand1 = rx; rand2 = rz;
    	
    for(n = 1; n <= freq_max; n++) {  
    
    	w0 = n*wcy;
    	phi0[4] = (w0*(y[index]/aa_norm+ly*(phase[4]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[5] = (w0*(y[index]/aa_norm+ly*(phase[5]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[6] = (w0*(y[index]/aa_norm+ly*(phase[6]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	
    	if (!random) {
    		uu4[1] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[4]);
    		uu4[2] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[5]); 
    		uu4[3] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[6]);
    	}
    
    }
    
    	rand1 = ry; rand2 = rz;
    	
    for(n = 1; n <= freq_max; n++) { 
    
    	w0 = n*wcx;
    	phi0[7] = (w0*(x[index]/aa_norm+lx*(phase[7]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[8] = (w0*(x[index]/aa_norm+lx*(phase[8]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	phi0[9] = (w0*(x[index]/aa_norm+lx*(phase[9]-0.5+rand1+rand2)))*Meter + golden*(n-1);
    	
    	if (!random) {
    		uu4[1] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[7]);
    		uu4[2] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[8]); 
    		uu4[3] += vel*(pow(w0/HH_geo,velocity_spec))*cos(phi0[9]);
    	}
    
    }
    	
        shift[1] = betax_p[index]; /* time level 1, like alpha_p: level 0 is two steps old at PRESTEP */
        shift[2] = betay_p[index];
        shift[3] = betaz_p[index];
			
		conf = exp(4.0*phi[index]);
  	        
        gg[0][0] = gtt[index];
        gg[0][1] = gtx[index];
        gg[0][2] = gty[index];
        gg[0][3] = gtz[index];
        gg[1][0] = gg[0][1];
        gg[2][0] = gg[0][2];
        gg[3][0] = gg[0][3];
        gg[1][1] = gxx[index];
        gg[2][2] = gyy[index];
        gg[3][3] = gzz[index];
        gg[1][2] = gxy[index];
        gg[1][3] = gxz[index];
        gg[2][3] = gyz[index];
        gg[2][1] = gxy[index];
        gg[3][1] = gxz[index];
        gg[3][2] = gyz[index];
        
        igg[0][0] = igtt[index];
        igg[0][1] = igtx[index];
        igg[0][2] = igty[index];
        igg[0][3] = igtz[index];
        igg[1][0] = igg[0][1];
        igg[2][0] = igg[0][2];
        igg[3][0] = igg[0][3];
        igg[1][1] = igxx[index];
        igg[2][2] = igyy[index];
        igg[3][3] = igzz[index];
        igg[1][2] = igxy[index];
        igg[1][3] = igxz[index];
        igg[2][3] = igyz[index];
        igg[2][1] = igg[1][2];
        igg[3][1] = igg[1][3];
        igg[3][2] = igg[2][3];
        
        uu3[1] = uu_x[index];
        uu3[2] = uu_y[index];
        uu3[3] = uu_z[index];
        
        
        for(m=1;m<4;m++) {
        	uu4[m] += uu3[m]; 
        }
        
    	uu2 = 0.0;
        
    	for(m=1;m<4;m++) {
      		for(n=1;n<4;n++) {
        		uu2  += gg[m][n]*uu4[m]*uu4[n];
      		}
    	}
    
    uu4[0] = sqrt(1.0 + uu2)/alpha_p[index];
    	
    	uu_t[index] = uu4[0];
    	uu_x[index] = uu4[1];
    	uu_y[index] = uu4[2];
    	uu_z[index] = uu4[3];
	
		beta[0] = beta_t[index];
		beta[1] = beta_x[index];
		beta[2] = beta_y[index];
		beta[3] = beta_z[index];
		
	for(m=1; m < 4; m++) {
  	 	vv3[m] = uu4[m]/(uu4[0]*alpha_p[index]) - shift[m];
	}
	
	vv_x[index] = vv3[1];
	vv_y[index] = vv3[2];
	vv_z[index] = vv3[3];
	
	
	rho_star[index] = rho[index]*uu4[0]*sqrtdetg[index];
	rho_star_p[index] = rho_star[index]; /* PRESTEP: MoL starts the step from time level 1 */
	
    omega = rho[index] + pp[index] + rho[index]*epsilon[index] + trQ[index];
		
/* Calculate the Tmunu for MHD */
  		
  		Ttt_mhd[index] = (omega+beta2[index])*uu_t[index]*uu_t[index] + (pp[index]+0.5*beta2[index])*igg[0][0] - 
  						 beta[0]*beta[0];
  		
  		Ttx_mhd[index] = (omega+beta2[index])*uu_t[index]*uu_x[index] + (pp[index]+0.5*beta2[index])*igg[0][1] - 
  						 beta[0]*beta[1];
  		Tty_mhd[index] = (omega+beta2[index])*uu_t[index]*uu_y[index] + (pp[index]+0.5*beta2[index])*igg[0][2] - 
  						 beta[0]*beta[2];
  		Ttz_mhd[index] = (omega+beta2[index])*uu_t[index]*uu_z[index] + (pp[index]+0.5*beta2[index])*igg[0][3] - 
  						 beta[0]*beta[3];
  		
        Txx_mhd[index] = (omega+beta2[index])*uu_x[index]*uu_x[index] + (pp[index]+0.5*beta2[index])*igg[1][1] - 
                         beta[1]*beta[1] + Qxx[index];
  		Tyy_mhd[index] = (omega+beta2[index])*uu_y[index]*uu_y[index] + (pp[index]+0.5*beta2[index])*igg[2][2] - 
  		                 beta[2]*beta[2] + Qyy[index];
  		Tzz_mhd[index] = (omega+beta2[index])*uu_z[index]*uu_z[index] + (pp[index]+0.5*beta2[index])*igg[3][3] - 
  		                 beta[3]*beta[3] + Qzz[index];
  		Txy_mhd[index] = (omega+beta2[index])*uu_x[index]*uu_y[index] + (pp[index]+0.5*beta2[index])*igg[1][2] -  
  		                 beta[1]*beta[2] + Qxy[index];
  		Txz_mhd[index] = (omega+beta2[index])*uu_x[index]*uu_z[index] + (pp[index]+0.5*beta2[index])*igg[1][3] - 
  		                 beta[1]*beta[3] + Qxz[index];
  		Tyz_mhd[index] = (omega+beta2[index])*uu_y[index]*uu_z[index] + (pp[index]+0.5*beta2[index])*igg[2][3] - 
  		                 beta[2]*beta[3] + Qyz[index];
  		
  	if (rho[index] <= 0.0) {
  	
    	Ttt_mhd[index] = beta2[index]*uu_t[index]*uu_t[index] - beta[0]*beta[0] + 0.5*beta2[index]*igg[0][0];
    	Ttx_mhd[index] = beta2[index]*uu_t[index]*uu_x[index] - beta[0]*beta[1] + 0.5*beta2[index]*igg[0][1];
  		Tty_mhd[index] = beta2[index]*uu_t[index]*uu_y[index] - beta[0]*beta[2] + 0.5*beta2[index]*igg[0][2];
  		Ttz_mhd[index] = beta2[index]*uu_t[index]*uu_z[index] - beta[0]*beta[3] + 0.5*beta2[index]*igg[0][3];
    	Txx_mhd[index] = beta2[index]*uu_x[index]*uu_x[index] - beta[1]*beta[1] + 0.5*beta2[index]*igg[1][1];
  		Tyy_mhd[index] = beta2[index]*uu_y[index]*uu_y[index] - beta[2]*beta[2] + 0.5*beta2[index]*igg[2][2];
  		Tzz_mhd[index] = beta2[index]*uu_z[index]*uu_z[index] - beta[3]*beta[3] + 0.5*beta2[index]*igg[3][3];
  		Txy_mhd[index] = beta2[index]*uu_x[index]*uu_y[index] - beta[1]*beta[2] + 0.5*beta2[index]*igg[1][2];
  		Txz_mhd[index] = beta2[index]*uu_x[index]*uu_z[index] - beta[1]*beta[3] + 0.5*beta2[index]*igg[1][3];
  		Tyz_mhd[index] = beta2[index]*uu_y[index]*uu_z[index] - beta[2]*beta[3] + 0.5*beta2[index]*igg[2][3];
  		
   }
   
   		Tmunu[0][0] = Ttt_mhd[index];
   		Tmunu[0][1] = Ttx_mhd[index];
   		Tmunu[0][2] = Tty_mhd[index];
   		Tmunu[0][3] = Ttz_mhd[index];
   		Tmunu[1][1] = Txx_mhd[index];
   		Tmunu[2][2] = Tyy_mhd[index];
   		Tmunu[3][3] = Tzz_mhd[index];
   		Tmunu[1][2] = Txy_mhd[index];
   		Tmunu[1][3] = Txz_mhd[index];
   		Tmunu[2][3] = Tyz_mhd[index];
   		
   		Tmunu[1][0] = Tmunu[0][1];
   		Tmunu[2][0] = Tmunu[0][2];
   		Tmunu[3][0] = Tmunu[0][3];
   		Tmunu[2][1] = Tmunu[1][2];
   		Tmunu[3][1] = Tmunu[1][3];
   		Tmunu[3][2] = Tmunu[2][3];
   
    for(m=1;m<4;m++) {
      for(n=1;n<4;n++) {
      	SS[m] += sqrtdetg[index]*gg[m][n]*Tmunu[0][n];
      }
    }
  		
        S_x[index] = SS[1];
  		S_y[index] = SS[2];
  		S_z[index] = SS[3];
  		
    	S_x_p[index] = S_x[index];
  		S_y_p[index] = S_y[index];
  		S_z_p[index] = S_z[index];
  		
        tau[index] = alpha_p[index]*sqrtdetg[index]*Tmunu[0][0]-rho_star[index];
        tau_p[index] = tau[index];
   
   
   			}
   
   		}
   
   } 
   
   }

}
    
#undef pi 
#undef Speed_Light 
#undef Meter
#undef Second

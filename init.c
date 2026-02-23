/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Shearing Box setup.

  Set initial conditions for a shearing box model in two or 
  three dimensions:
  \f[ 
    \rho = \left\{\begin{array}{ll}
      1              & \quad{\rm(unstratified)} \\ \noalign{\medskip}
     \exp(-z^2/H^2) & \quad{\rm(stratified)}
   \end{array}\right.
    ;\quad 
    v_y = -q\Omega x\,; \quad
    p = \rho c_s^2\,; \quad
    \vec{B} = \left\{\begin{array}{ll}
     (0,0,B_z)          & \quad{\rm(net\,flux)} \\ \noalign{\medskip}
     (0,0,B_z\sin 2\pi x/L_x) &  \quad{\rm(no\,net\,flux)} 
    \end{array}\right.
   \f]
  where, by default, the angular rotation frequency is \f$\Omega = 1\f$ 
  while the shear parameter is \f$ q = 3/2 \f$ (Keplerian rotation).
  In the stratified case the scale height is given by 
  \f$ H = \sqrt{2}c_s/\Omega \f$. 
  The parameters controlling the model are the elements of the 
  array \c g_inputParam:
 
  - <tt>g_inputParam[BETA]</tt>: sets the plasma beta (midplane),
     \f$ B_z = \sqrt{2c_s^2/\beta} \f$;
  - <tt>g_inputParam[CSOUND]</tt>: sets the speed of sound \f$ c_s \f$.
 
  The additional constants \c NET_FLUX and \c STRATIFICATION are 
  defined inside \c definitions.h and are used to:
 
  - \c NET_FLUX (\c YES/\c NO): set the magnetic field configuration 
     corresponding to a net magnetic flux (\c YES) or zero-net flux
     (\c NO);
  - \c STRATIFICATION (\c YES/\c NO): enable or disable stratified shearing 
    box models. With stratification, density and vertical gravity are changed.
    
  The \c Shearing_Box/ directory contains several configurations 
  for different purposes:

  <CENTER>
  Conf.|DIM|NET_FLUX|STRAT.|T. STEPPING|RECONSTR. | EOS      |Ref
  -----|---|--------|------|---------- |----------|----------|-------
   #01 | 2 | YES    | NO   | HANCOCK   |LINEAR    |ISOTHERMAL|  -
   #02 | 2 | YES    | NO   | ChTr      |PARABOLIC |ISOTHERMAL|  -
   #03 | 3 | YES    | NO   | RK2       |LINEAR    |ISOTHERMAL|[Bod08]
   #04 | 3 | YES    | NO   | RK2       |LINEAR    |ISOTHERMAL|[Bod08]
   #05 | 3 | YES    | NO   | ChTr      |PARABOLIC |ISOTHERMAL|[Bod08]
   #06 | 3 | YES    | NO   | ChTr      |PARABOLIC |ISOTHERMAL|[Bod08]
   #07 | 3 | NO     | NO   | RK2       |LINEAR    |ISOTHERMAL|[Mig12]
   #08 | 3 | NO     | NO   | RK2       |LINEAR    |ISOTHERMAL|[Mig12] (*)
   #09 | 3 | NO     | NO   | ChTr      |PARABOLIC |ISOTHERMAL|[Mig12]
   #10 | 3 | NO     | NO   | ChTr      |PARABOLIC |ISOTHERMAL|[Mig12] (*)
   #11 | 3 | NO     | YES  | HANCOCK   |LINEAR    |ISOTHERMAL|[Bod14] 
   #12 | 3 | NO     | YES  | HANCOCK   |LINEAR    |IDEAL     |[Bod12] (^)
   #13 | 3 | NO     | NO   | HANCOCK   |LINEAR    |IDEAL     |(**)
   #14 | 3 | YES    | NO   | RK3       |WENO3     |IDEAL     |(**)
  </CENTER>

  (*) used with FARGO to be compared to the previous configurations.
  
  (**) as conf. #9 but with IDEAL eos and FARGO.
  
  (^) This a simplified version of the [Bod12] setup.
      The actual configuration was also modifying the Riemann solver flux
      to guarantee zero mass flux across top and bottom boundary.

  \image html sb.06.png  "Density and magnetic field lines for configuration #06 at t = 50 using a grid resolution of 64 x 256 x 64."

  \author A. Mignone (andrea.mignone@unito.it)
  \date   March 2, 2017

  \b References:
     - [Bod08]: "Aspect ratio dependence in magnetorotational instability 
                 shearing box simulations" Bodo et al. A&A (2008) 487, 1
     - [Mig12]: "A conservative orbital advection scheme for simulations of
                 magnetized shear flows with the PLUTO code",
                 Mignone et al., A&A (2012) 545, Sec. 3.3.2
     - [Bod12]: "Magnetorotational turbulence in stratified shearing boxes
                 with perfect gas equation of state and finite thermal diffusivity",
                 Bodo et al., ApJ (2012) 761, 116
     - [Bod14]: "On the Convergence of Magnetorotational Turbulence in 
                 Stratified Isothermal Shearing Boxes" Bodo et al. (2014) 787 L13
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "local_pluto.h"

/* ********************************************************************* */
void Init (double *v, double x, double y, double z)
/*
 *
 *********************************************************************** */
{
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*! 
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
  #ifndef SHEARINGBOX
  print ("! ShearingBox module has not been included.\n");
  print ("! Cannot continue.\n");
  QUIT_PLUTO(1);
  #endif
  g_gamma      = 5.0/3.0;  
  /* set pointer shortcuts */
  int i, j, k, nv;
  double *x1 = grid->x[IDIR];
  double *x2 = grid->x[JDIR];
  double *x3 = grid->x[KDIR];

  double mu = MeanMolecularWeight((double*)d->Vc);
  printLog("> Mean molecular weight [mu] = %.3f\n", mu);

  /* -- seed random numbers differently for each processor -- */
  srand(time(NULL) + prank);
  double noise_amplitude = 1.0e-06;

  double g_minCoolingTemp = g_inputParam[TCL];
  #if FLOOR_FLUIDS != NO
  double nmin     = 1.0e-08; /* minimum number density in cm^-3 */
  g_smallDensity  = (nmin*((CONST_mp*mu)/UNIT_DENSITY));
  g_smallPressure = (nmin*g_minCoolingTemp*CONST_kB)/(UNIT_DENSITY*pow(UNIT_VELOCITY,2));
  #endif
  
  /* background properties in code units */
  double rhoback = 1.0; 
  double mach    = g_inputParam[MACH];
  double pback   = 1.0/(g_gamma*pow(mach, 2.));
  /* To test stability set TCL to hot gas temperature and CHI to 1 in pluto.ini */
  #if TEST_STABILITY == NO
  double vcloud  = 1.0;
  #else
  double vcloud  = 0.0;
  #endif 

  /* cloud properties in code units */
  double chi       = g_inputParam[CHI];
  double x3_offset = (g_inputParam[HEIGHT]*CONST_pc*1.0e+03)/UNIT_LENGTH;

  /* background temperature and sound speed in code units */ 
  double Tback     = chi*g_inputParam[TCL]; // K
  double cs_back   = sqrt(g_gamma*CONST_kB*Tback/(mu*CONST_mp))/UNIT_VELOCITY;
  #if STRATIFICATION == YES
  double H  = sqrt(2.0/g_gamma)*cs_back/SB_OMEGA;   /* pressure scale height */
  #endif

  /* ---- Main Loop ---- */
  double rnd;
  TOT_LOOP(k,j,i) {
    double distance = sqrt(pow(x1[i], 2.) + pow(x2[j], 2.) + pow(x3[k]-x3_offset, 2.));
    rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
    d->Vc[RHO][k][j][i] = rhoback*(1.0 + noise_amplitude*rnd);
    // rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0; 
    d->Vc[PRS][k][j][i] = pback*(1.0 + noise_amplitude*rnd);
    #if STRATIFICATION == YES
    d->Vc[RHO][k][j][i] *= exp(-(x3[k]*x3[k] - x3_offset*x3_offset)/(H*H));
    d->Vc[PRS][k][j][i] *= exp(-(x3[k]*x3[k] - x3_offset*x3_offset)/(H*H));
    #endif
    d->Vc[RHO][k][j][i] = ((distance <= 1.0)? chi : 1.) * d->Vc[RHO][k][j][i];
    rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
    d->Vc[VX1][k][j][i] = noise_amplitude*rnd;
    d->Vc[VX2][k][j][i] = -SB_Q*SB_OMEGA*x1[i];
    rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
    #if TEST_STABILITY == NO
    d->Vc[VX3][k][j][i] = ((distance <= 1.0)? (vcloud*(1.0 + noise_amplitude*rnd)) : (noise_amplitude*rnd));
    #else
    d->Vc[VX3][k][j][i] = noise_amplitude*rnd;
    #endif
    #ifdef FARGO
    d->Vc[FARGO_W][k][j][i] = -SB_Q*SB_OMEGA*x1[i];
    d->Vc[VX2][k][j][i]    -= d->Vc[FARGO_W][k][j][i];
    #endif
    rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
    d->Vc[TRC][k][j][i] = (distance <= 1.0)? (1.0 + noise_amplitude*rnd) : (noise_amplitude*rnd);
  } // end of TOT_LOOP
}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/*! 
 * Compute volume-integrated magnetic pressure, Maxwell and
 * Reynolds stresses. Save them to "averages.dat"
 *
 *********************************************************************** */
{
  // int    i,j,k;
  // double *dx, *dy, *dz;
  // double *x, *y, *z;
  // double Lx, Ly, Lz, tot_vol;
  // FILE *fp;
  // static int first_call = 1;
  // double pm = 0.0;

  /* -- compute domain sizes and box volume -- */

  // Lx = g_domEnd[IDIR] - g_domBeg[IDIR];
  // Ly = g_domEnd[JDIR] - g_domBeg[JDIR];
  // Lz = g_domEnd[KDIR] - g_domBeg[KDIR];

  // tot_vol = Lx*Ly*Lz;

  /* -- pointers to mesh spacing and coordinates -- */

  // dx = grid->dx[IDIR]; dy = grid->dx[JDIR]; dz = grid->dx[KDIR];
  // x = grid->x[IDIR];   y = grid->x[JDIR];   z = grid->x[KDIR];

  /* ------------------------------------------------------------
    Main analysis loop.
    Compute volume-integrated magnetic pressure and stresses
   ------------------------------------------------------------ */

  
  // DOM_LOOP(k,j,i){
  // }

  // /* -- parallel reduce -- */

  // #ifdef PARALLEL
  // MPI_Allreduce (&pm, &scrh, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  // pm = scrh;
  // MPI_Barrier (MPI_COMM_WORLD);
  // #endif

  /* -- only proc #0 writes ascii data-file to disk -- */

  // if (prank == 0){
  //   static double tpos = -1.0;
  //   if (g_stepNumber == 0){   /* -- open for writing if initial step -- */
  //     char fname[64];
  //     sprintf (fname, "%s/averages.dat",RuntimeGet()->output_dir); 
  //     fp = fopen(fname,"w");
  //     fprintf (fp,"# %4s  %12s  %12s  %12s  %12s\n",
  //                  "time","  step  "," <B^2/2> "," <Bx*By> ","<rho*ux*duy>");
  //     first_call = 0;
  //   }else{
  //     if (tpos < 0.0){  /* obtain time coordinate of last written line */
  //       char   sline[512];
  //       fp = fopen("averages.dat","r");
  //       if (fp == NULL){
  //         print ("! Analysis(): file averages.dat not found\n");
  //         QUIT_PLUTO(1);
  //       }
  //       while (fgets(sline, 512, fp))  {
  //       }
  //       sscanf(sline, "%lf\n",&tpos);
  //       fclose(fp);
  //     }
  //     fp = fopen("averages.dat","a");
  //   }
  //   if (g_time > tpos){ /* -- write -- */
  //     fprintf (fp, "%12.6e  %4d  %12.6e\n", 
  //              g_time, g_stepNumber, pm);
  //   }
  //   fclose(fp);
  // }
}
/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid) 
/*! 
 *  The user-defined boundary is used to impose stress-free boundary
 *  and purely vertical magnetic field at the top and bottom boundaries,
 *  as done in Bodo et al. (2012).
 *  In addition, constant temperature and hydrostatic balance are imposed.
 *  For instance, at the bottom boundary, one has:
 *  \f[
 *     \left\{\begin{array}{lcl}
 *      \DS  \frac{dp}{dz} &=& \rho g_z  \\ \noalign{\medskip}
 *            p            &=& \rho c_s^2
 *     \end{array}\right.
 *     \qquad\Longrightarrow\qquad
 *     \frac{p_{k+1}-p_k}{\Delta z} = \frac{p_{k} + p_{k+1}}{2c_s^2}g_z
 *  \f]
 *  where \f$g_z\f$ is the value of gravity at the lower boundary.
 *  Solving for \f$p_k\f$ at the bottom boundary where \f$k=k_b-1\f$
 *  gives:
 *  \f[
 *     \left\{\begin{array}{lcl}
 *       p_k   &=& \DS  p_{k+1} \frac{1-a}{1+a}  \\ \noalign{\medskip}
 *      \rho_k &=& \DS \frac{p_k}{c_s^2}
 *     \end{array}\right.
 *     \qquad\mathrm{where}\qquad
 *     a = \frac{\Delta z g_z}{2c_s^2} > 0 
 *  \f]
 *  where, for simplicity, we keep constant temperature in the ghost
 *  zones rather than at the boundary interface (this seems to give a
 *  more stable behavior and avoids negative densities).
 *  A similar treatment holds at the top boundary.
 *********************************************************************** */
{
  static int first_call = 1;
  /* -- seed random numbers differently for each processor -- */
  if (first_call == 1){
    srand(time(NULL) + prank);
    first_call = 0;
  }
  double noise_amplitude = 1.0e-06;

  /* set pointer shortcuts */
  int i, j, k, nv;
  double *x1 = grid->x[IDIR];
  double *x2 = grid->x[JDIR];
  double *x3 = grid->x[KDIR];

  double *dx1 = grid->dx[IDIR];
  double *dx2 = grid->dx[JDIR];
  double *dx3 = grid->dx[KDIR];

  double mu = MeanMolecularWeight((double*)d->Vc);

  /* background properties in code units */
  double rhoback = 1.0; 
  double mach    = g_inputParam[MACH];
  double pback   = 1.0/(g_gamma*pow(mach, 2.));
  #if TEST_STABILITY == NO
  double vcloud  = 1.0;
  #else
  double vcloud  = 0.0;
  #endif

  /* cloud properties in code units */
  double chi       = g_inputParam[CHI];
  double x3_offset = (g_inputParam[HEIGHT]*CONST_pc*1.0e+03)/UNIT_LENGTH;

  /* background temperature and sound speed in code units */ 
  double Tback     = chi*g_inputParam[TCL]; // K
  double cs_back   = sqrt(g_gamma*CONST_kB*Tback/(mu*CONST_mp))/UNIT_VELOCITY;
  #if STRATIFICATION == YES
  double H  = sqrt(2.0/g_gamma)*cs_back/SB_OMEGA;   /* pressure scale height */
  #endif

  if (side == 0) {    /* -- Density threshold -- */
    DOM_LOOP(k,j,i){
      #if FLOOR_FLUIDS != NO
      if (d->Vc[RHO][k][j][i] < g_smallDensity) d->Vc[RHO][k][j][i] = g_smallDensity;
      if (d->Vc[PRS][k][j][i] < g_smallPressure) d->Vc[PRS][k][j][i] = g_smallPressure;
      #endif
      double temperature = (d->Vc[PRS][k][j][i]/d->Vc[RHO][k][j][i]) * KELVIN*mu;
      if (temperature<g_inputParam[TCL])
        d->Vc[PRS][k][j][i] = d->Vc[RHO][k][j][i]*g_inputParam[TCL]/(KELVIN*mu);
    }
  }

  double rnd;
  if (side == X3_BEG || side == X3_END){  /* -- X3_END boundary -- */
    if (box->vpos == CENTER){
      BOX_LOOP(box,k,j,i){
        int k_choice = (side == X3_END)? KEND : KBEG;
        rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
        d->Vc[RHO][k][j][i] =  rhoback*(1.0 + noise_amplitude*rnd);
        rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0; 
        d->Vc[PRS][k][j][i] = pback*(1.0 + noise_amplitude*rnd);
        #if STRATIFICATION == YES
        #if BOOST != NO
        d->Vc[RHO][k][j][i] *= exp(-((x3[k]+g_boost_travel)*(x3[k]+g_boost_travel) - x3_offset*x3_offset)/(H*H));
        d->Vc[PRS][k][j][i] *= exp(-((x3[k]+g_boost_travel)*(x3[k]+g_boost_travel) - x3_offset*x3_offset)/(H*H));
        #else
        d->Vc[RHO][k][j][i] *= exp(-(x3[k]*x3[k] - x3_offset*x3_offset)/(H*H));
        d->Vc[PRS][k][j][i] *= exp(-(x3[k]*x3[k] - x3_offset*x3_offset)/(H*H));
        #endif
        #endif
        rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
        d->Vc[VX1][k][j][i] = d->Vc[VX1][k_choice][j][i]; // noise_amplitude*rnd;
        // q[k][j][i] = q[KBEG][j][i];
        // q[k][j][i] = q[KEND][j][i];
        d->Vc[VX2][k][j][i] = -SB_Q*SB_OMEGA*x1[i]; // d->Vc[VX2][k_choice][j][i]; //
        rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
        d->Vc[VX3][k][j][i] =  d->Vc[VX3][k_choice][j][i]; // noise_amplitude*rnd; //
        #ifdef FARGO
        d->Vc[FARGO_W][k][j][i] = -SB_Q*SB_OMEGA*x1[i];
        d->Vc[VX2][k][j][i]    -= d->Vc[FARGO_W][k][j][i];
        #endif
        rnd = 2.0 * ((double)(rand())/((double)RAND_MAX + 1.0)) - 1.0;
        d->Vc[TRC][k][j][i] = d->Vc[TRC][k_choice][j][i]; // noise_amplitude*rnd;
      }
    }
  }

  // if (side == X3_BEG) {  /* -- X3_BEG boundary -- */
  //   double gz, a;
  //   if (box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       gz = -g_domBeg[KDIR]*SB_OMEGA*SB_OMEGA;  /* < 0 */
  //       a  = 0.5*dx3[k]*gz/(cs_back*cs_back);
  //       #if EOS == IDEAL
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][KBEG][j][i]*(1.0 - a)/(1.0 + a);
  //       d->Vc[RHO][k][j][i] = d->Vc[PRS][k][j][i]/(cs_back*cs_back); 
  //       #elif EOS == ISOTHERMAL
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][KBEG][j][i]*(1.0 - a)/(1.0 + a);
  //       #endif
  //       d->Vc[VX1][k][j][i]  =  d->Vc[VX1][2*KBEG-k+1][j][i];  
  //       d->Vc[VX2][k][j][i]  =  d->Vc[VX2][2*KBEG-k+1][j][i];  
  //       d->Vc[VX3][k][j][i]  = -d->Vc[VX3][2*KBEG-k+1][j][i];
  //     }
  //   }
  // }

  // if (side == X3_END) {  /* -- X3_END boundary -- */
  //   double gz, a;
  //   if (box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       gz = -g_domEnd[KDIR]*SB_OMEGA*SB_OMEGA;  /* < 0 */
  //       a  = 0.5*dx3[k]*gz/(cs_back*cs_back);
  //       #if EOS == IDEAL
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][KEND][j][i]*(1.0 + a)/(1.0 - a);
  //       d->Vc[RHO][k][j][i] = d->Vc[PRS][k][j][i]/(cs_back*cs_back); 
  //       #elif EOS == ISOTHERMAL
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][KEND][j][i]*(1.0 + a)/(1.0 - a);
  //       #endif
  //       d->Vc[VX1][k][j][i]  =  d->Vc[VX1][2*KEND-k+1][j][i];  
  //       d->Vc[VX2][k][j][i]  =  d->Vc[VX2][2*KEND-k+1][j][i];  
  //       d->Vc[VX3][k][j][i]  = -d->Vc[VX3][2*KEND-k+1][j][i];
  //     }
  //   }
  // }
	
}

/* ********************************************************************* */
void BodyForceVector (double *v, double *g, double x, double y, double z)
/*!
 *  Include gravitational force in the shearing box module.
 *  Coriolis terms are included elsewhere.
 *
 *  Note: with FARGO, gravity in the x-direction must not be included.
 *  
 *********************************************************************** */
{
  double zb  = g_domBeg[KDIR], ze  = g_domEnd[KDIR];
  double x3_offset = (g_inputParam[HEIGHT]*CONST_pc*1.0e+03)/UNIT_LENGTH;

  #ifdef FARGO
  g[IDIR] = 0.0;
  #else
  g[IDIR] = 2.0*SB_OMEGA*SB_OMEGA*SB_Q*x;
  #endif
  g[JDIR] = 0.0;

  #if STRATIFICATION == YES
  #if BOOST != NO
  g[KDIR] = -SB_OMEGA*SB_OMEGA*(z+g_boost_travel);
  #else
  g[KDIR] = -SB_OMEGA*SB_OMEGA*z;
  #endif

/* -----------------------------------------------------------
    With CTU and a reflective vertical boundary, gravity must
    be symmetrized since the predictor step of CTU does not
    not preserve the symmetry.
   ----------------------------------------------------------- */
  #if BOOST != NO
  #ifdef CTU   
  if      (z > ze) g[KDIR] += 2.0*SB_OMEGA*SB_OMEGA*(ze+g_boost_travel);
  else if (z < zb) g[KDIR] += 2.0*SB_OMEGA*SB_OMEGA*(zb+g_boost_travel);
  #endif
  #else 
  #ifdef CTU   
  if      (z > ze) g[KDIR] += 2.0*SB_OMEGA*SB_OMEGA*ze;
  else if (z < zb) g[KDIR] += 2.0*SB_OMEGA*SB_OMEGA*zb;
  #endif
  #endif

  #else
  g[KDIR] = 0.0; 
  #endif
}
/* ********************************************************************* */
double BodyForcePotential(double x, double y, double z)
/*
 * Return the gravitational potential as function of the coordinates.
 *
 *********************************************************************** */
{
  double zb  = g_domBeg[KDIR], ze = g_domEnd[KDIR];
  double x3_offset = (g_inputParam[HEIGHT]*CONST_pc*1.0e+03)/UNIT_LENGTH;
  double psi;
 
  #if STRATIFICATION == YES
  #if BOOST != NO
  psi = SB_OMEGA*SB_OMEGA*(0.5*(z+g_boost_travel)*(z+g_boost_travel) - SB_Q*x*x);
  #else
  psi = SB_OMEGA*SB_OMEGA*(0.5*z*z - SB_Q*x*x);
  #endif
  #if BOOST != NO
  #ifdef CTU /* see note in BodyForceVector() */
  if (z > ze) psi -= 2.0*SB_OMEGA*SB_OMEGA*(ze+g_boost_travel) *(z - ze);
  if (z < zb) psi -= 2.0*SB_OMEGA*SB_OMEGA*(zb+g_boost_travel) *(z - zb); 
  #endif
  #else
  #ifdef CTU /* see note in BodyForceVector() */
  if (z > ze) psi -= 2.0*SB_OMEGA*SB_OMEGA*ze *(z - ze);
  if (z < zb) psi -= 2.0*SB_OMEGA*SB_OMEGA*zb *(z - zb); 
  #endif
  #endif
  return psi;
  #else
  return -SB_Q*SB_OMEGA*SB_OMEGA*x*x;
  #endif
}


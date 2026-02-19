#if BOOST != NO
#include "pluto.h"
#include "local_pluto.h"

void ApplyBoost (const Data *d, double dt, timeStep *Dts, Grid *grid)
/*!
 * Integrate cooling and reaction source terms.
 *
 * \param [in,out]  d     pointer to Data structure
 * \param [in]     dt     the time step to be taken
 * \param [out]    Dts    pointer to the Time_Step structure
 * \param [in]     grid   pointer to an array of Grid structures
 *
 *********************************************************************** */
{
  int k, j, i, nv;
  double *x1, *x2, *x3;
  double *dx1, *dx2, *dx3;
  double dV;

  x1  = grid->x[IDIR];   x2 = grid->x[JDIR];   x3 = grid->x[KDIR];
  dx1 = grid->dx[IDIR]; dx2 = grid->dx[JDIR]; dx3 = grid->dx[KDIR];

  double x3_offset = (g_inputParam[HEIGHT]*CONST_pc*1.0e+03)/UNIT_LENGTH;
  double Lx3 = grid->xend_glob[KDIR] - grid->xbeg_glob[KDIR];
  
  /* --- variables used --- */
  double rho, vx3;
  double vx3_cl = 0.;
  double mass = 0.;
  double tracerTopEdge = 0.1*grid->xbeg_glob[KDIR];
  
  /* ----- Main Loop ----- */
  DOM_LOOP(k,j,i){
    dV  = grid->dV[k][j][i];
    rho = d->Vc[RHO][k][j][i];
    vx3 = d->Vc[VX3][k][j][i];  // z-velocity 

    if ((grid->xl[KDIR][k] > tracerTopEdge) && (d->Vc[TRC][k][j][i] >= 1e-4))
        tracerTopEdge = grid->xl[KDIR][k];

    vx3_cl += vx3 * rho * d->Vc[TRC][k][j][i] * dV;
    mass   += rho * d->Vc[TRC][k][j][i] * dV;
  }
  
  #ifdef PARALLEL
  int count = 2;
  int tmp = 0;
  double sendArray[count], recvArray[count];

  sendArray[tmp++] = vx3_cl;  sendArray[tmp++] = mass; 
    
  // MPI_Reduce(sendArray, recvArray, count, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Allreduce(sendArray, recvArray, count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);

  tmp = 0;
  vx3_cl = recvArray[tmp++];   mass   = recvArray[tmp++];
  #endif // end of PARALLEL

  vx3_cl /= mass; /* com velocity */
  
  #ifdef PARALLEL
  double dummy;
  MPI_Allreduce(&tracerTopEdge, &dummy, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  tracerTopEdge = dummy;
  #endif
  // g_tracerTopEdge =  tracerTopEdge;
  // printLog("> Applying boost (time=%f) with vx3_cl = %f and tracerTopEdge = %f, Lx3=%f\n", g_time, vx3_cl, tracerTopEdge, Lx3);
  if ( (fabs(tracerTopEdge-grid->xbeg_glob[KDIR])>(0.9*Lx3)) && (vx3_cl>0) ) {
    // g_vcloud += vx3_cl; // frame velocity wrt lab
    // printLog("> Applying boost (time=%f) with vx3_cl = %f\n", g_time, vx3_cl);
    printLog("> Applying boost (time=%f) with vx3_cl = %f and tracerTopEdge = %f\n", g_time, vx3_cl, tracerTopEdge);
    TOT_LOOP(k,j,i){
      d->Vc[VX3][k][j][i] -= vx3_cl;
    }
  
    #ifdef PARALLEL
    /* This call communicates the field update across processor */
    Boundary (d, ALL_DIR, grid);
    MPI_Barrier (MPI_COMM_WORLD);
    #endif
    RBox dom_box;
    RBoxDefine (0, NX1_TOT-1, 0,  NX2_TOT-1, 0, NX3_TOT-1, CENTER, &dom_box);
    PrimToCons3D (d->Vc, d->Uc, &dom_box, grid);

    g_vz_ini_frame += vx3_cl;
  }
  g_boost_travel += g_vz_ini_frame*dt;
  return ;
}
#endif
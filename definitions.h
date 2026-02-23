#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     VECTOR
#define  COOLING                        TABULATED
#define  RECONSTRUCTION                 PARABOLIC
#define  TIME_STEPPING                  RK3
#define  NTRACER                        1
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            4
#define  MULTIPLE_LOG_FILES             YES
#define  SHOW_TIME_STEPS                YES

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  INCLUDE_LES                    NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  RADIATION                      NO
#define  ROTATING_FRAME                 NO
// #define  DIVB_CONTROL                   CONSTRAINED_TRANSPORT
#define  TEST_STABILITY                 NO
#define  FLOOR_FLUIDS                   YES

/* -- user-defined parameters (labels) -- */

#define  MACH                           0
#define  CHI                            1
#define  TCL                            2
#define  HEIGHT                         3

/* [Beg] user-defined constants (do not change this line) */

#define  LIMITER                        VANLEER_LIM
#define  CT_EMF_AVERAGE                 CT_CONTACT
#define  ASSIGN_VECTOR_POTENTIAL        YES
#define  NET_FLUX                       NO
#define  STRATIFICATION                 YES
#define  TC_SATURATED_FLUX              NO
#define  INTERNAL_BOUNDARY              YES
#define  COOL_TIMESTEP_LIMIT            NO

/* [End] user-defined constants (do not change this line) */

#define UNIT_DENSITY                    3.090e-27
#define UNIT_LENGTH                     9.467e+19
#define UNIT_VELOCITY                   3.171e+07

/* Parameters for the shearing box model (see shearingbox.h) */
/**< The shear parameter, \f$\DS q = -\HALF\frac{d\log\Omega^2}{d\log R} \f$. */
#define SB_Q                            1.03
/**< Disk local orbital frequency \f$ \Omega_0 = \Omega(R_0)\f$.  */
#define SB_OMEGA                        3.85e-03
#define BOOST                           NO

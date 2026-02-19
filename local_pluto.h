#include <stdbool.h>
#if BOOST != NO
extern double g_boost_travel;
extern double g_vz_ini_frame;
extern void ApplyBoost(const Data *, double, timeStep *, Grid *);
#endif
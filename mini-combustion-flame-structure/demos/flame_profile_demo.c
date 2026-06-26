// Demo: flame profile visualization data
#include "flame_types.h"
#include "flame_structure.h"
#include <stdio.h>
int main(void){LaminarFlameState st={300,2200,101325,1.0,0.4,5e-5,0,1.18,0.2,2e-5,0,1.0,10,100,0.01,0,1e9,0.47};printf("# eta T[K] heat_release[W/m3] progress
");for(int i=0;i<100;i++){double eta=-5+10.0*i/99;double t=flame_temperature_premixed_1d(eta,st.tu,st.tb,st.ze);double q=flame_heat_release_profile(eta,st.q_dot_max,st.ze);double c=flame_progress_variable(eta,st.tu,st.tb,st.ze);printf("0.0000 0.0 0.00e+00 0.0000
",eta,t,q,c);}return 0;}

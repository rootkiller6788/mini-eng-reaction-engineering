/**
 * @file test_flame_stability.c - Tests for flame stability
 */
#include "flame_types.h"
#include "flame_stability.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int r=0,p=0;
#define T(n) do{r++;printf("  TEST: %s... ",n);}while(0)
#define P() do{p++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL L%d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))

int main(void){
printf("=== Test: flame_stability ===\n");
T("Blow-off gradient");{
double g=flame_blowoff_velocity_gradient(0.4,0.002);
C(g>0);C(flame_blowoff_velocity_gradient(0,0.002)<0);
}P();
T("Quenching distance");{
double dq=flame_quenching_distance(5e-5,10);
C(dq>0);C(dq>5e-5);
C(flame_quenching_distance(0,10)<0);
}P();
T("Flashback velocity");{
double vf=flame_flashback_velocity(0.4,0.001,0.002);
C(vf>0);C(vf<0.4);
}P();
T("Extinction strain rate");{
double k=flame_extinction_strain_rate(0.4,2e-5);
C(k>0);C(k<1e5);
C(flame_extinction_strain_rate(0,2e-5)<0);
}P();
T("Scalar dissipation");{
double chi=flame_extinction_scalar_dissipation(0.4,0.065,2e-5);
C(chi>0);
C(flame_extinction_scalar_dissipation(0.4,0,2e-5)<0);
}P();
T("Bluff-body blow-off");{
double ubo=flame_blowoff_bluff_body(0.4,0.01,0.002,3.0);
C(ubo>0.4);C(ubo>0);
C(flame_blowoff_bluff_body(0,0.01,0.002,3)<0);
}P();
T("Residence/chemical time");{
double tr=flame_residence_time(0.1,10);
CA(tr,0.01,0.001);
double tc=flame_chemical_time_scale(5e-5,0.4);
CA(tc,1.25e-4,1e-6);
}P();
T("Stabilization criterion");{
C(flame_stabilization_criterion(0.01,0.001,5,10)==1);
C(flame_stabilization_criterion(0.0001,0.01,5,10)==0);
C(flame_stabilization_criterion(0.01,0.001,15,10)==0);
}P();
T("Critical Damkohler");{
double dac=flame_critical_damkohler(0.4,0.1,2.0,5e-5);
C(dac>0);
C(flame_critical_damkohler(0,0.1,2,5e-5)<0);
}P();
T("Quenching parameter");{
double q=flame_quenching_parameter(500,300,2200);
C(q>0&&q<1);
C(flame_quenching_parameter(500,2000,1000)<0);
}P();
T("Lifted flame height");{
double h=flame_lifted_height(0.005,30,0.4,1.2,0.65);
C(h>0);C(h<1.0);
C(flame_lifted_height(0,30,0.4,1.2,0.65)<0);
}P();
printf("\n%d/%d tests passed\n",p,r);
return(p==r)?0:1;
}

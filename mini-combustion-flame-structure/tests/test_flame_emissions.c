/**
 * @file test_flame_emissions.c - Tests for combustion emissions
 */
#include "flame_types.h"
#include "flame_emissions.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int r=0,p=0;
#define T(n) do{r++;printf("  TEST: %s... ",n);}while(0)
#define P() do{p++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL L%d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))

int main(void){
printf("=== Test: flame_emissions ===\n");
T("Thermal NOx rate");{
double rate=flame_nox_thermal_rate(2200,1e-3,10);
C(rate>=0);
C(flame_nox_thermal_rate(0,1e-3,10)<0);
}P();
T("O atom equilibrium");{
double o_eq=flame_o_atom_equilibrium(2200,5);
C(o_eq>0);C(o_eq<1);
C(flame_o_atom_equilibrium(0,1)<0);
}P();
T("OH equilibrium");{
double oh=flame_oh_equilibrium(2200,5,3);
C(oh>0);
C(flame_oh_equilibrium(0,1,1)<0);
}P();
T("Prompt NOx rate");{
double rate=flame_nox_prompt_rate(2000,0.1,5,10);
C(rate>=0);
C(flame_nox_prompt_rate(0,1,1,1)<0);
}P();
T("Fuel NOx rate");{
double r=flame_nox_fuel_rate(0.01,1.0,0.5);
C(r>0);
C(flame_nox_fuel_rate(-0.1,1,0.5)<0);
}P();
T("CO oxidation rate");{
double r=flame_co_oxidation_rate(1800,0.01,1e-3);
C(r>=0);
C(flame_co_oxidation_rate(0,0.01,1e-3)<0);
}P();
T("CO equilibrium");{
double co=flame_co_equilibrium(0.1,0.05,0.1,1.5);
C(co>0);
C(flame_co_equilibrium(0.1,0.05,0,0)<0);
}P();
T("Sooting tendency");{
C(flame_sooting_tendency(FUEL_METHANE,3.0)==1);
C(flame_sooting_tendency(FUEL_METHANE,1.0)==0);
C(flame_sooting_tendency(FUEL_HYDROGEN,3.0)==0);
}P();
T("Soot yield");{
double y=flame_soot_yield(FUEL_METHANE,2.5,2000,101325);
C(y>=0);
y=flame_soot_yield(FUEL_METHANE,1.0,2000,101325);
CA(y,0.0,0.001);
}P();
T("Emission indices");{
CombustorParameters cp={COMBUSTOR_TYPE_GAS_TURBINE_CAN,"test",0.1,600,1e6,10,0.5,0.005,10};
EmissionIndices ei;
C(flame_compute_emissions(&cp,&ei)==0);
C(ei.ei_nox>=0);C(ei.ei_co>=0);C(ei.ei_co2>0);
}P();
T("Residence time correction");{
double ei=flame_nox_residence_time_correction(10,0.01,0.005,0.5);
C(ei>0);
C(flame_nox_residence_time_correction(10,0,0.005,0.5)<0);
}P();
printf("\n%d/%d tests passed\n",p,r);
return(p==r)?0:1;
}

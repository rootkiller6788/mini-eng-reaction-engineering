/**
 * @file test_flame_structure.c - Tests for flame structure and profiles
 */
#include "flame_types.h"
#include "flame_structure.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int r=0,p=0;
#define T(n) do{r++;printf("  TEST: %s... ",n);}while(0)
#define P() do{p++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL L%d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))

int main(void){
printf("=== Test: flame_structure ===\n");

T("Temperature profile");{
double t=flame_temperature_premixed_1d(0.0,300,2200,10);
CA(t,2200,10) /* eta=0 is reaction zone center */;
t=flame_temperature_premixed_1d(-5,300,2200,10);
CA(t,300,15);
t=flame_temperature_premixed_1d(1.0,300,2200,10);
C(t>2100);
C(flame_temperature_premixed_1d(0,0,2200,10)<0);
}P();

T("Heat release profile");{
double q=flame_heat_release_profile(0,1e9,10);
CA(q,1e9,1e3);
q=flame_heat_release_profile(1.0,1e9,10);
C(q<1e9);
q=flame_heat_release_profile(3.0,1e9,10);
C(q<1e3) /*far from peak*/;
}P();

T("Progress variable");{
double c=flame_progress_variable(-1,300,2200,10);
C(c>0&&c<1);
c=flame_progress_variable(-5,300,2200,10);
CA(c,0,0.01);
c=flame_progress_variable(3,300,2200,10);
CA(c,1.0,0.01);
}P();

T("Species profile");{
double yf,yo2;
flame_species_profile_premixed(-1,0.055,0.23,300,2200,10,&yf,&yo2);
C(yf>0&&yf<0.055&&yo2>0&&yo2<0.23);
}P();

T("Product species - lean");{
SpeciesMoleFractions sp;
C(flame_product_species(FUEL_METHANE,0.8,1800,&sp)==0);
C(sp.x_co2>0);C(sp.x_h2o>0);C(sp.x_o2>0);C(sp.x_n2>0);
double sum=sp.x_co2+sp.x_h2o+sp.x_o2+sp.x_n2+sp.x_co+sp.x_h2;
CA(sum,1.0,0.01);
}P();

T("Product species - rich");{
SpeciesMoleFractions sp;
C(flame_product_species(FUEL_METHANE,1.3,1800,&sp)==0);
C(sp.x_co2>0);C(sp.x_h2o>0);C(sp.x_co>=0);C(sp.x_h2>=0);
}P();

T("Flame zone determination");{
C(flame_determine_zone(-5,10)==FLAME_ZONE_UNBURNED);
C(flame_determine_zone(-0.5,10)==FLAME_ZONE_PREHEAT);
C(flame_determine_zone(0,10)==FLAME_ZONE_REACTION);
C(flame_determine_zone(5,10)==FLAME_ZONE_POST_FLAME);
}P();

T("CO2 dissociation");{
double xco=flame_co2_dissociation(2500,101325,1.0);
C(xco>=0&&xco<0.3);
xco=flame_co2_dissociation(1000,101325,1.0);
CA(xco,0.0,0.001);
}P();

T("Mixture fraction temperature");{
double t=flame_temperature_from_mixture_fraction(0.065,0.065,300,2200,300);
CA(t,2200,10);
t=flame_temperature_from_mixture_fraction(0.0,0.065,300,2200,300);
CA(t,300,15);
t=flame_temperature_from_mixture_fraction(1.0,0.065,300,2200,300);
CA(t,300,15);
}P();

T("Burke-Schumann solve");{
BurkeSchumannFlame bs={0.01,0.05,0.5,0.5,2e-5,0,0,0};
C(flame_burke_schumann_solve(&bs)==0);
C(bs.flame_height>0);
C(bs.is_overventilated==1);
bs.r_inner=0;C(flame_burke_schumann_solve(&bs)!=0);
}P();

T("Temperature profile allocation");{
LaminarFlameState st;
st.tu=300;st.tb=2200;st.ze=10;st.q_dot_max=1e9;
FlameTemperatureProfile prof;
C(flame_compute_temperature_profile(50,-5,5,&st,&prof)==0);
C(prof.n_points==50);
C(prof.temperature[0]>290&&prof.temperature[0]<350);
C(prof.temperature[49]>2100);
flame_temperature_profile_free(&prof);
C(prof.n_points==0);
}P();

printf("\n%d/%d tests passed\n",p,r);
return(p==r)?0:1;
}

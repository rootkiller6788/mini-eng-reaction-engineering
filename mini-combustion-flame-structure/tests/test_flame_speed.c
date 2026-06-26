/**
 * @file test_flame_speed.c - Tests for laminar flame speed models
 */
#include "flame_types.h"
#include "flame_speed.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int r=0,p=0;
#define T(n) do{r++;printf("  TEST: %s... ",n);}while(0)
#define P() do{p++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL L%d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))
int main(void){
printf("=== Test: flame_speed ===\n");
T("Mallard-Le Chatelier");{
double s=flame_speed_mallard_le_chatelier(0.1,1.2,1200,300,800,2200,100);
C(s>0&&s<10);C(flame_speed_mallard_le_chatelier(0.1,0,1200,300,800,2200,100)<0);
}P();
T("ZFK");{
double s=flame_speed_zeldovich_fk(2e-5,1e9,1.5e5,300,2200,0);
C(s>0&&s<5);C(flame_speed_zeldovich_fk(0,1e9,1.5e5,300,2200,0)<0);
}P();
T("Metghalchi-Keck");{
double s=flame_speed_metghalchi_keck(FUEL_METHANE,1.0,298,1.0);
C(s>30&&s<50);
s=flame_speed_metghalchi_keck(FUEL_HYDROGEN,1.8,298,1.0);
C(s>200);
C(flame_speed_metghalchi_keck(FUEL_NUM_FUELS,1.0,298,1.0)<0);
}P();
T("Gulder");{
double s=flame_speed_gulder(FUEL_METHANE,1.0);
C(s>30&&s<50);
s=flame_speed_gulder(FUEL_ACETYLENE,1.3);
C(s>100);
}P();
T("Flame thickness");{
double dl=flame_thickness_thermal(2e-5,0.4);
C(dl>1e-5&&dl<1e-3);
double dr=flame_thickness_reaction_zone(dl,10);
C(dr<dl);C(flame_thickness_thermal(0,0.4)<0);
}P();
T("Mass flux");{CA(flame_speed_from_mass_flux(0.48,1.2),0.4,0.01);}P();
T("Temp correction");{
double s=flame_speed_temperature_correction(0.4,500,298,2.0);
C(s>0.4);C(flame_speed_temperature_correction(0.4,0,298,2)<0);
}P();
T("Press correction");{
double s=flame_speed_pressure_correction(0.4,0.5e5,1e5,-0.3);
C(s>0.4);
}P();
T("Diluent");{
double s=flame_speed_diluent_correction(0.4,0.1,2.1);
C(s<0.4);
}P();
T("Bunsen cone");{
CA(flame_speed_bunsen_cone(1.0,23.58),0.4,0.01);
C(flame_speed_bunsen_cone(0,30)<0);
}P();
T("Markstein");{
CA(flame_markstein_length(1.0,5e-5),5e-5,1e-10);
}P();
T("Stretch rate");{
CA(flame_stretch_rate(0.01,0.001),0.1,0.001);
}P();
T("Stretched linear");{
double s=flame_speed_stretched(0.4,5e-5,100);
C(s<0.4);C(flame_speed_stretched(0.4,5e-5,10000)==0);
}P();
T("Stretched nonlinear");{
double s=flame_speed_stretched_nonlinear(0.4,5e-5,100,1e-6,50);
C(s>=-1 && s<=0.4);
}P();
printf("\n%d/%d tests passed\n",p,r);
return(p==r)?0:1;
}

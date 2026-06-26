/**
 * @file test_flame_turbulent.c - Tests for turbulent combustion
 */
#include "flame_types.h"
#include "flame_turbulent.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int r=0,p=0;
#define T(n) do{r++;printf("  TEST: %s... ",n);}while(0)
#define P() do{p++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL L%d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))

int main(void){
printf("=== Test: flame_turbulent ===\n");
T("Turbulent Reynolds");{
double ret=flame_turbulent_reynolds(2.0,0.01,1.5e-5);
C(ret>0);
C(flame_turbulent_reynolds(2,0.01,0)<0);
}P();
T("Kolmogorov length");{
double lk=flame_kolmogorov_length(0.01,1000);
C(lk<0.01);C(lk>0);
}P();
T("Kolmogorov time");{
double tk=flame_kolmogorov_time(0.01,2.0,1.5e-5);
C(tk>0);C(tk<1);
}P();
T("Taylor microscale");{
double lt=flame_taylor_microscale(0.01,1000);
C(lt<0.01);C(lt>0);
}P();
T("Damkohler ST");{
double st=flame_st_damkohler(0.4,0.8);
C(st>0.4);
C(flame_st_damkohler(0,0.8)<0);
}P();
T("Peters ST");{
double st=flame_st_peters(0.4,0.8,2.0,0.7);
C(st>0.4);
C(flame_st_peters(0,0.8,2,0.7)<0);
}P();
T("Zimont ST");{
double st=flame_st_zimont(0.4,0.8,0.01,2e-5,0.52);
C(st>0);
C(flame_st_zimont(0,0.8,0.01,2e-5,0.52)<0);
}P();
T("Borghi regime");{
TurbulentRegime tr=flame_borghi_regime(2.0,100);
C(tr==TURB_REGIME_WRINKLED||tr==TURB_REGIME_CORRUGATED||tr==TURB_REGIME_THIN_RXNS);
tr=flame_borghi_regime(0.5,1000);
C(tr==TURB_REGIME_CORRUGATED||tr==TURB_REGIME_WRINKLED);
}P();
T("Turbulent state");{
TurbulentFlameState ts;
C(flame_compute_turbulent_state(0.4,5e-5,2e-5,0.8,0.01,1.5e-5,&ts)==0);
C(ts.re_t>0);C(ts.da>0);C(ts.ka>0);C(ts.st>0);
C(ts.l_kolmogorov>0);C(ts.t_kolmogorov>0);
}P();
T("Brush thickness");{
double dt=flame_turbulent_brush_thickness(5e-5,0.8,0.4,1.0);
C(dt>5e-5);
C(flame_turbulent_brush_thickness(0,0.8,0.4,1)<0);
}P();
T("Flame surface density");{
double sd=flame_surface_density(0.5,0.001,1.0);
C(sd>0);} 
P();
T("Wrinkling factor");{
double xi=flame_wrinkling_factor(0.8,0.4);
CA(xi,2.0,0.01);
C(flame_wrinkling_factor(0.8,0)<0);
}P();
T("Gibson scale");{
double lg=flame_gibson_scale(0.01,0.4,0.8);
C(lg>0);C(lg<0.01);
C(flame_gibson_scale(0.01,0.4,0)<0);
}P();
printf("\n%d/%d tests passed\n",p,r);
return(p==r)?0:1;
}

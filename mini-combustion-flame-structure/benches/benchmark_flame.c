// Benchmark: laminar flame speed computations
#include "flame_types.h"
#include "flame_speed.h"
#include <stdio.h>
#include <time.h>
int main(void){clock_t s=clock();for(int i=0;i<100000;i++)flame_speed_metghalchi_keck(FUEL_METHANE,1.0,298,1.0);printf("MK: 0 calls/s
",100000.0/((double)(clock()-s)/CLOCKS_PER_SEC));return 0;}

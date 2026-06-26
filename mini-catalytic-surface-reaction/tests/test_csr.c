/*
 * test_csr.c -- Tests for Catalytic Surface Reaction module
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "csr_core.h"
#include "csr_isotherm.h"
#include "csr_kinetics.h"
#include "csr_microkinetic.h"
#include "csr_reactor.h"
#include "csr_analysis.h"

#define EPS 1e-6
static int tests_run = 0;
static int tests_passed = 0;

static void test_result(int passed, const char *name) {
    tests_run++;
    if (passed) { tests_passed++; printf("  PASS: %s\n", name); }
    else { printf("  FAIL: %s\n", name); }
}

static void test_catalyst_init(void) {
    csr_catalyst_t cat;
    csr_catalyst_init(&cat, "Pt/Al2O3", "Pt", "Al2O3", 150.0, CSR_SITE_DENSITY_PT111, 0.3);
    int ok = (strcmp(cat.name, "Pt/Al2O3") == 0) && (fabs(cat.bet_surface_area_m2pg-150.0)<EPS);
    test_result(ok, "catalyst_init");
}

static void test_site_balance(void) {
    csr_surface_state_t state;
    csr_surface_state_init(&state, 2);
    strcpy(state.species[0].species_name, "CO"); state.species[0].theta = 0.3;
    strcpy(state.species[1].species_name, "O"); state.species[1].theta = 0.2;
    state.vacant_fraction = 0.5;
    double dev = csr_site_balance_check(&state);
    test_result(fabs(dev) < EPS, "site_balance");
    csr_surface_state_free(&state);
}

static void test_arrhenius(void) {
    double k1 = csr_arrhenius_rate(1e13, 100.0, 500.0);
    double k2 = csr_arrhenius_rate(1e13, 100.0, 600.0);
    test_result(k1 > 0.0 && k2 > k1, "arrhenius_rate");
    double T[] = {400,450,500,550,600}, k[5], A, Ea;
    for (int i=0;i<5;i++) k[i]=csr_arrhenius_rate(1e12,80.0,T[i]);
    double R2 = csr_arrhenius_ln_linear_fit(T,k,5,&A,&Ea);
    test_result(R2>0.99 && fabs(Ea-80.0)<5.0, "arrhenius_fit");
}

static void test_tof(void) {
    double tof = csr_compute_tof(1e-5, CSR_SITE_DENSITY_PT111, 1.0);
    test_result(tof > 0.0 && tof < 1e5, "compute_tof");
}

static void test_langmuir(void) {
    double t = csr_langmuir_coverage(1e-5, 100000.0);
    test_result(t>0.0 && t<1.0, "langmuir_coverage");
    t = csr_langmuir_dissociative_coverage(1e-5, 100000.0);
    test_result(t>0.0 && t<1.0, "langmuir_dissociative");
}

static void test_bet(void) {
    double sa = csr_bet_surface_area(50.0, 1.62e-19);
    test_result(sa>0.0 && sa<1000.0, "bet_surface_area");
}

static void test_lh_rate(void) {
    csr_lh_params_t p; memset(&p,0,sizeof(p));
    p.k_surface_s1=1e5; p.Ea_surface_kJ_per_mol=80.0;
    p.K_A_Pa1=1e-6; p.K_B_Pa1=1e-7;
    p.delta_H_A_kJ_per_mol=-50; p.delta_H_B_kJ_per_mol=-40;
    double r = csr_lh_rate_competitive(&p,50000,50000,500.0,NULL,NULL,0);
    test_result(r>0.0, "lh_rate");
}

static void test_er_rate(void) {
    csr_er_params_t p; p.k_er_s1=1e4; p.Ea_er_kJ_per_mol=60.0;
    p.K_A_Pa1=1e-6; p.delta_H_A_kJ_per_mol=-45;
    test_result(csr_er_rate(&p,50000,50000,500.0)>=0.0, "er_rate");
}

static void test_thiele(void) {
    double phi = csr_thiele_modulus_first_order(1e-4, 100.0, 1e-7);
    test_result(phi>0.0, "thiele_modulus");
}

static void test_effectiveness(void) {
    double eta = csr_effectiveness_factor_sphere(1.0);
    test_result(eta>0.0 && eta<=1.0, "effectiveness_sphere");
    eta = csr_effectiveness_factor_slab(5.0);
    test_result(eta>0.0 && eta<=1.0, "effectiveness_slab");
}

static void test_redhead(void) {
    double E = csr_redhead_desorption_energy(400.0, 2.0, 1e13);
    test_result(E>50.0 && E<300.0, "redhead_energy");
}

static void test_sabatier(void) {
    double a = csr_sabatier_volcano(-100.0, 80.0, -160.0);
    test_result(a>=0.0 && a<=1.0, "sabatier_volcano");
}

int main(void) {
    printf("=== CSR Test Suite ===\n");
    test_catalyst_init();
    test_site_balance();
    test_arrhenius();
    test_tof();
    test_langmuir();
    test_bet();
    test_lh_rate();
    test_er_rate();
    test_thiele();
    test_effectiveness();
    test_redhead();
    test_sabatier();
    printf("=== %d/%d passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}

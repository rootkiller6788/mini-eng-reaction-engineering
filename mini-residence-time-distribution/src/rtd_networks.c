/**
 * @file rtd_networks.c
 * @brief Reactor network RTD computation — series, parallel, recycle, bypass
 *
 * Industrial reactors are rarely simple PFR or CSTR. Real systems consist
 * of interconnected reactor networks. This module computes the overall RTD
 * of a network by composing individual reactor RTDs according to the
 * network topology.
 *
 * Key identities:
 *   - Series: E_overall = E1 * E2 (convolution)
 *   - Parallel: E_overall = f₁E₁ + f₂E₂ (weighted sum)
 *   - Recycle: E_overall = (1-R) Σ R^{k-1} E^{*k}
 *
 * References:
 *   - Levenspiel (1999) Ch.15 — Reactor Networks
 *   - Westerterp et al. (1984) "Chemical Reactor Design and Operation"
 *   - Nauman (2008) "Residence Time Theory", IEC Research 47(11), 3752-3766
 */

#include "rtd_networks.h"
#include "rtd_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * L6: Network Construction
 * ------------------------------------------------------------------------- */

ReactorNetwork rtd_network_create(size_t n_nodes, size_t n_connections) {
    ReactorNetwork network;
    memset(&network, 0, sizeof(ReactorNetwork));
    
    network.nodes = (ReactorNode*)calloc(n_nodes, sizeof(ReactorNode));
    network.connections = (NetworkConnection*)calloc(n_connections, sizeof(NetworkConnection));
    network.n_nodes = 0;
    network.n_connections = 0;
    network.inlet_node = -1;
    network.outlet_node = -1;
    
    /* Pre-allocate but track actual used count separately */
    if (network.nodes == NULL || network.connections == NULL) {
        free(network.nodes);
        free(network.connections);
        memset(&network, 0, sizeof(ReactorNetwork));
        return network;
    }
    
    /* We'll use the allocated size as capacity, tracked separately */
    return network;
}

void rtd_network_free(ReactorNetwork *network) {
    if (network == NULL) return;
    
    /* Free custom RTD curves in nodes */
    for (size_t i = 0; i < network->n_nodes; i++) {
        if (network->nodes[i].custom_rtd != NULL) {
            rtd_curve_free(network->nodes[i].custom_rtd);
            free(network->nodes[i].custom_rtd);
        }
    }
    
    free(network->nodes);
    free(network->connections);
    memset(network, 0, sizeof(ReactorNetwork));
}

int rtd_network_add_node(ReactorNetwork *network, ReactorType type,
                          double tau, double parameter) {
    /* Simple: use n_nodes as both index and count (up to capacity) */
    if (network == NULL || network->nodes == NULL) return -1;
    
    size_t idx = network->n_nodes;
    network->nodes[idx].id = (int)idx;
    network->nodes[idx].type = type;
    network->nodes[idx].tau = tau;
    network->nodes[idx].parameter = parameter;
    network->nodes[idx].custom_rtd = NULL;
    
    network->n_nodes++;
    return (int)idx;
}

int rtd_network_add_connection(ReactorNetwork *network, int from_id,
                                int to_id, double flow_fraction) {
    if (network == NULL || network->connections == NULL) return -1;
    
    size_t idx = network->n_connections;
    network->connections[idx].from_id = from_id;
    network->connections[idx].to_id = to_id;
    network->connections[idx].flow_fraction = flow_fraction;
    
    network->n_connections++;
    return 0;
}

void rtd_network_set_terminals(ReactorNetwork *network, int inlet_id, int outlet_id) {
    if (network == NULL) return;
    network->inlet_node = inlet_id;
    network->outlet_node = outlet_id;
}

/* ---------------------------------------------------------------------------
 * L6: Series Network RTD
 *
 * Computes the overall RTD by sequentially convolving each node's RTD
 * along the series path.
 * ------------------------------------------------------------------------- */

/**
 * @brief Get RTD of a single node
 */
static RtdCurve get_node_rtd(const ReactorNode *node, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (node == NULL) return curve;
    
    switch (node->type) {
        case REACTOR_CSTR:
            curve = rtd_model_cstr(node->tau, n_points, 8.0 * node->tau);
            break;
        case REACTOR_PFR:
            curve = rtd_model_pfr(node->tau, n_points);
            break;
        case REACTOR_DISPERSION:
            curve = rtd_model_dispersion_open(node->parameter, node->tau, n_points);
            break;
        case REACTOR_LAMINAR:
            curve = rtd_model_laminar_flow(node->tau, n_points);
            break;
        case REACTOR_CUSTOM_RTD:
            if (node->custom_rtd != NULL) {
                /* Copy the custom RTD */
                curve = rtd_curve_create(
                    (const double*)&node->custom_rtd->points[0].time,
                    (const double*)&node->custom_rtd->points[0].e_value,
                    node->custom_rtd->n_points);
            }
            break;
        default:
            break;
    }
    
    return curve;
}

RtdCurve rtd_network_series_rtd(const ReactorNetwork *network, size_t n_points) {
    RtdCurve overall;
    memset(&overall, 0, sizeof(RtdCurve));
    
    if (network == NULL || network->nodes == NULL || network->n_nodes == 0) {
        return overall;
    }
    
    /* Find the series path: inlet → node0 → node1 → ... → outlet */
    /* For a simple series network, nodes are connected sequentially */
    
    /* Build ordered node list */
    int *order = (int*)malloc(network->n_nodes * sizeof(int));
    int *visited = (int*)calloc(network->n_nodes, sizeof(int));
    
    if (order == NULL || visited == NULL) {
        free(order); free(visited);
        return overall;
    }
    
    /* Simple topological sort: follow connections from inlet */
    int current = network->inlet_node;
    size_t n_ordered = 0;
    
    while (current >= 0 && (size_t)current < network->n_nodes && !visited[current]) {
        visited[current] = 1;
        order[n_ordered++] = current;
        
        /* Find next node */
        int next = -1;
        for (size_t c = 0; c < network->n_connections; c++) {
            if (network->connections[c].from_id == current && 
                network->connections[c].flow_fraction > 0.0) {
                next = network->connections[c].to_id;
                break;
            }
        }
        current = next;
    }
    
    free(visited);
    
    if (n_ordered == 0) {
        free(order);
        return overall;
    }
    
    /* Convolve RTDs in order */
    RtdCurve accum = get_node_rtd(&network->nodes[order[0]], n_points);
    
    for (size_t i = 1; i < n_ordered; i++) {
        RtdCurve next_rtd = get_node_rtd(&network->nodes[order[i]], n_points);
        if (next_rtd.points == NULL) continue;
        
        RtdCurve convolved = rtd_series_convolution(&accum, &next_rtd, n_points);
        
        if (i > 1) rtd_curve_free(&accum);
        rtd_curve_free(&next_rtd);
        accum = convolved;
    }
    
    free(order);
    return accum;
}

/* ---------------------------------------------------------------------------
 * L6: Parallel Network RTD
 * ------------------------------------------------------------------------- */

RtdCurve rtd_network_parallel_rtd(const ReactorNetwork *network, size_t n_points) {
    RtdCurve overall;
    memset(&overall, 0, sizeof(RtdCurve));
    
    if (network == NULL || network->nodes == NULL || network->n_nodes < 2) {
        return overall;
    }
    
    /* Sum weighted RTDs for each parallel path */
    /* Find paths from inlet to outlet via breadth-first search */
    
    /* For simple parallel network: each node has its own path inlet→node→outlet */
    /* flow_fraction determines weight */
    
    RtdCurve *path_rtds = (RtdCurve*)calloc(network->n_nodes, sizeof(RtdCurve));
    double *weights = (double*)calloc(network->n_nodes, sizeof(double));
    size_t n_paths = 0;
    
    if (path_rtds == NULL || weights == NULL) {
        free(path_rtds); free(weights);
        return overall;
    }
    
    /* Identify parallel branches: connections from inlet */
    for (size_t c = 0; c < network->n_connections; c++) {
        if (network->connections[c].from_id == network->inlet_node) {
            int node_id = network->connections[c].to_id;
            double fraction = network->connections[c].flow_fraction;
            
            if (node_id >= 0 && (size_t)node_id < network->n_nodes) {
                path_rtds[n_paths] = get_node_rtd(&network->nodes[node_id], n_points);
                weights[n_paths] = fraction;
                n_paths++;
            }
        }
    }
    
    if (n_paths == 0) {
        free(path_rtds); free(weights);
        return overall;
    }
    
    /* Build output grid */
    double t_max = 0.0;
    for (size_t p = 0; p < n_paths; p++) {
        if (path_rtds[p].points != NULL) {
            double t_last = path_rtds[p].points[path_rtds[p].n_points - 1].time;
            if (t_last > t_max) t_max = t_last;
        }
    }
    
    double *times = (double*)malloc(n_points * sizeof(double));
    double *e_vals = (double*)calloc(n_points, sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        for (size_t p = 0; p < n_paths; p++) rtd_curve_free(&path_rtds[p]);
        free(path_rtds); free(weights);
        return overall;
    }
    
    double dt = t_max / (double)(n_points - 1);
    double w_sum = 0.0;
    for (size_t p = 0; p < n_paths; p++) w_sum += weights[p];
    
    for (size_t i = 0; i < n_points; i++) {
        times[i] = (double)i * dt;
        for (size_t p = 0; p < n_paths; p++) {
            if (path_rtds[p].points != NULL && w_sum > 0.0) {
                /* Evaluate RTD of this path at time[i] */
                double e_val = 0.0;
                for (size_t j = 0; j < path_rtds[p].n_points - 1; j++) {
                    if (times[i] >= path_rtds[p].points[j].time &&
                        times[i] <= path_rtds[p].points[j+1].time) {
                        double alpha = (times[i] - path_rtds[p].points[j].time) /
                                       (path_rtds[p].points[j+1].time - path_rtds[p].points[j].time);
                        e_val = path_rtds[p].points[j].e_value + 
                                alpha * (path_rtds[p].points[j+1].e_value - path_rtds[p].points[j].e_value);
                        break;
                    }
                }
                e_vals[i] += (weights[p] / w_sum) * e_val;
            }
        }
    }
    
    overall = rtd_curve_create(times, e_vals, n_points);
    
    free(times); free(e_vals);
    for (size_t p = 0; p < n_paths; p++) rtd_curve_free(&path_rtds[p]);
    free(path_rtds); free(weights);
    
    return overall;
}

/* ---------------------------------------------------------------------------
 * L6: General Network RTD
 * ------------------------------------------------------------------------- */

RtdCurve rtd_network_compute_rtd(const ReactorNetwork *network, size_t n_points) {
    RtdCurve result;
    memset(&result, 0, sizeof(RtdCurve));
    
    if (network == NULL || network->nodes == NULL || network->n_nodes == 0) {
        return result;
    }
    
    /* Classify topology: series, parallel, or mixed */
    /* Count edges from inlet and to outlet */
    int n_from_inlet = 0;
    int n_to_outlet = 0;
    
    for (size_t c = 0; c < network->n_connections; c++) {
        if (network->connections[c].from_id == network->inlet_node) n_from_inlet++;
        if (network->connections[c].to_id == network->outlet_node) n_to_outlet++;
    }
    
    /* Dispatch to appropriate method */
    if (n_from_inlet == 1 && n_to_outlet == 1) {
        /* Likely series configuration */
        result = rtd_network_series_rtd(network, n_points);
    } else if (n_from_inlet > 1) {
        /* Parallel configuration */
        result = rtd_network_parallel_rtd(network, n_points);
    } else {
        /* General: process via path enumeration */
        /* For simplicity, fall back to a series-parallel decomposition */
        /* First try series, then parallel */
        RtdCurve s_res = rtd_network_series_rtd(network, n_points);
        if (s_res.points != NULL && s_res.n_points > 0) {
            result = s_res;
        } else {
            result = rtd_network_parallel_rtd(network, n_points);
        }
    }
    
    return result;
}

/* ---------------------------------------------------------------------------
 * L6: Network Validation
 * ------------------------------------------------------------------------- */

int rtd_network_validate(const ReactorNetwork *network) {
    if (network == NULL) return 1;
    if (network->n_nodes == 0) return 1;
    if (network->inlet_node < 0 || network->outlet_node < 0) return 3;
    if (network->inlet_node >= (int)network->n_nodes ||
        network->outlet_node >= (int)network->n_nodes) return 3;
    
    /* Check connectivity: BFS from inlet */
    int *visited = (int*)calloc(network->n_nodes, sizeof(int));
    int *queue = (int*)malloc(network->n_nodes * sizeof(int));
    
    if (visited == NULL || queue == NULL) {
        free(visited); free(queue);
        return 1;
    }
    
    int q_head = 0, q_tail = 0;
    queue[q_tail++] = network->inlet_node;
    visited[network->inlet_node] = 1;
    
    while (q_head < q_tail) {
        int node = queue[q_head++];
        for (size_t c = 0; c < network->n_connections; c++) {
            if (network->connections[c].from_id == node &&
                !visited[network->connections[c].to_id]) {
                visited[network->connections[c].to_id] = 1;
                queue[q_tail++] = network->connections[c].to_id;
            }
        }
    }
    
    int outlet_reachable = visited[network->outlet_node];
    
    /* Check flow balance at branch points */
    int flow_balanced = 1;
    for (size_t i = 0; i < network->n_nodes; i++) {
        int node_id = (int)i;
        double sum_out = 0.0;
        int n_out = 0;
        for (size_t c = 0; c < network->n_connections; c++) {
            if (network->connections[c].from_id == node_id) {
                sum_out += network->connections[c].flow_fraction;
                n_out++;
            }
        }
        /* If branching, total fraction should sum to ~1 */
        if (n_out > 1 && fabs(sum_out - 1.0) > 0.05) {
            flow_balanced = 0;
        }
    }
    
    free(visited); free(queue);
    
    if (!outlet_reachable) return 1;
    if (!flow_balanced) return 2;
    
    return 0;
}

/* ---------------------------------------------------------------------------
 * L7: Pre-built Industrial Configurations
 * ------------------------------------------------------------------------- */

ReactorNetwork rtd_network_cstr_cascade(int n_cstrs, double total_tau) {
    ReactorNetwork network = rtd_network_create((size_t)n_cstrs + 2, (size_t)n_cstrs + 1);
    
    if (network.nodes == NULL || n_cstrs < 1) return network;
    
    /* Create inlet and outlet virtual nodes */
    int inlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    /* (inlet virtual node - minimal RTD) */
    
    double tau_per_cstr = total_tau / (double)n_cstrs;
    
    int prev_id = inlet;
    for (int i = 0; i < n_cstrs; i++) {
        int cstr_id = rtd_network_add_node(&network, REACTOR_CSTR, tau_per_cstr, 0.0);
        rtd_network_add_connection(&network, prev_id, cstr_id, 1.0);
        prev_id = cstr_id;
    }
    
    /* Outlet virtual node */
    int outlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    rtd_network_add_connection(&network, prev_id, outlet, 1.0);
    
    rtd_network_set_terminals(&network, inlet, outlet);
    
    return network;
}

ReactorNetwork rtd_network_pfr_recycle(double pfr_tau, double recycle_ratio) {
    ReactorNetwork network = rtd_network_create(4, 4);
    
    if (network.nodes == NULL) return network;
    
    /* Inlet mixer node */
    int mixer = rtd_network_add_node(&network, REACTOR_CSTR, 0.001 * pfr_tau, 0.0);
    
    /* PFR */
    int pfr = rtd_network_add_node(&network, REACTOR_PFR, pfr_tau, 100.0);
    
    /* Splitter */
    int splitter = rtd_network_add_node(&network, REACTOR_CSTR, 0.001 * pfr_tau, 0.0);
    
    /* Outlet (sink) */
    int outlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    
    /* Connections: mixer → PFR → splitter → [outlet, back to mixer] */
    rtd_network_add_connection(&network, mixer, pfr, 1.0);
    rtd_network_add_connection(&network, pfr, splitter, 1.0);
    rtd_network_add_connection(&network, splitter, outlet, 1.0 - recycle_ratio / (1.0 + recycle_ratio));
    rtd_network_add_connection(&network, splitter, mixer, recycle_ratio / (1.0 + recycle_ratio));
    
    rtd_network_set_terminals(&network, mixer, outlet);
    
    return network;
}

ReactorNetwork rtd_network_cstr_pfr_series(double cstr_tau, double pfr_tau) {
    ReactorNetwork network = rtd_network_create(4, 3);
    
    if (network.nodes == NULL) return network;
    
    int inlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    int cstr = rtd_network_add_node(&network, REACTOR_CSTR, cstr_tau, 0.0);
    int pfr = rtd_network_add_node(&network, REACTOR_PFR, pfr_tau, 100.0);
    int outlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    
    rtd_network_add_connection(&network, inlet, cstr, 1.0);
    rtd_network_add_connection(&network, cstr, pfr, 1.0);
    rtd_network_add_connection(&network, pfr, outlet, 1.0);
    
    rtd_network_set_terminals(&network, inlet, outlet);
    
    return network;
}

ReactorNetwork rtd_network_parallel_cstrs(int n_parallel, double tau_per_cstr) {
    ReactorNetwork network = rtd_network_create((size_t)n_parallel + 2, 
                                                  (size_t)(2 * n_parallel));
    
    if (network.nodes == NULL || n_parallel < 1) return network;
    
    int inlet = rtd_network_add_node(&network, REACTOR_CSTR, 0.001 * tau_per_cstr, 0.0);
    int outlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    
    double frac = 1.0 / (double)n_parallel;
    
    for (int i = 0; i < n_parallel; i++) {
        int cstr_id = rtd_network_add_node(&network, REACTOR_CSTR, tau_per_cstr, 0.0);
        rtd_network_add_connection(&network, inlet, cstr_id, frac);
        rtd_network_add_connection(&network, cstr_id, outlet, 1.0);
    }
    
    rtd_network_set_terminals(&network, inlet, outlet);
    
    return network;
}

ReactorNetwork rtd_network_with_bypass(ReactorType reactor_type, double reactor_tau,
                                        double reactor_param, double bypass_fraction) {
    ReactorNetwork network = rtd_network_create(4, 4);
    
    if (network.nodes == NULL) return network;
    
    if (bypass_fraction < 0.0) bypass_fraction = 0.0;
    if (bypass_fraction > 0.5) bypass_fraction = 0.5;
    
    /* Splitter */
    int splitter = rtd_network_add_node(&network, REACTOR_CSTR, 0.001 * reactor_tau, 0.0);
    
    /* Reactor */
    int reactor = rtd_network_add_node(&network, reactor_type, reactor_tau, reactor_param);
    
    /* Mixer */
    int mixer = rtd_network_add_node(&network, REACTOR_CSTR, 0.001 * reactor_tau, 0.0);
    
    /* Outlet */
    int outlet = rtd_network_add_node(&network, REACTOR_PFR, 0.0, 100.0);
    
    /* Split: 1-bypass through reactor, bypass directly to mixer */
    rtd_network_add_connection(&network, splitter, reactor, 1.0 - bypass_fraction);
    rtd_network_add_connection(&network, splitter, mixer, bypass_fraction);
    rtd_network_add_connection(&network, reactor, mixer, 1.0);
    rtd_network_add_connection(&network, mixer, outlet, 1.0);
    
    rtd_network_set_terminals(&network, splitter, outlet);
    
    return network;
}

/**
 * @file rtd_networks.h
 * @brief RTD analysis for reactor networks and complex flow systems
 *
 * Real chemical plants consist of reactor networks: series, parallel,
 * recycle, and branched configurations. This module computes the
 * overall RTD from network topology.
 *
 * Knowledge coverage: L6 Engineering Problems, L7 Applications
 *
 * References:
 *   - Levenspiel (1999) Ch.15 — Reactor Networks
 *   - Westerterp, van Swaaij, Beenackers (1984) "Chemical Reactor Design"
 */

#ifndef RTD_NETWORKS_H
#define RTD_NETWORKS_H

#include "rtd_core.h"
#include "rtd_models.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L6: Reactor Network Topologies
 * ------------------------------------------------------------------------- */

/**
 * @brief Reactor type enumeration for network building
 */
typedef enum {
    REACTOR_CSTR,
    REACTOR_PFR,
    REACTOR_DISPERSION,
    REACTOR_LAMINAR,
    REACTOR_CUSTOM_RTD
} ReactorType;

/**
 * @brief Reactor node in a network
 */
typedef struct {
    int id;                     /**< Unique node identifier */
    ReactorType type;           /**< Reactor type */
    double tau;                 /**< Mean residence time [s] */
    double parameter;           /**< Model parameter (N for tanks, Pe for dispersion) */
    RtdCurve *custom_rtd;       /**< Custom RTD curve (for CUSTOM_RTD type) */
} ReactorNode;

/**
 * @brief Connection between reactor nodes
 */
typedef struct {
    int from_id;                /**< Source node ID */
    int to_id;                  /**< Destination node ID */
    double flow_fraction;       /**< Fraction of flow along this path [0,1] */
} NetworkConnection;

/**
 * @brief Reactor network topology
 */
typedef struct {
    ReactorNode *nodes;         /**< Array of reactor nodes */
    size_t n_nodes;             /**< Number of nodes */
    NetworkConnection *connections; /**< Array of connections */
    size_t n_connections;       /**< Number of connections */
    int inlet_node;             /**< ID of inlet node */
    int outlet_node;            /**< ID of outlet node */
} ReactorNetwork;

/* ---------------------------------------------------------------------------
 * L6: Network Construction and Computation
 * ------------------------------------------------------------------------- */

/**
 * @brief Create a reactor network
 *
 * @param n_nodes Maximum number of nodes
 * @param n_connections Maximum number of connections
 * @return Initialized empty network
 *
 * Complexity: O(1)
 */
ReactorNetwork rtd_network_create(size_t n_nodes, size_t n_connections);

/**
 * @brief Free reactor network memory
 * @param network Pointer to network
 */
void rtd_network_free(ReactorNetwork *network);

/**
 * @brief Add a reactor node to the network
 *
 * @param network Target network
 * @param type Reactor type
 * @param tau Mean residence time [s]
 * @param parameter Model parameter
 * @return Assigned node ID, -1 on error
 *
 * Complexity: O(1)
 */
int rtd_network_add_node(ReactorNetwork *network, ReactorType type,
                          double tau, double parameter);

/**
 * @brief Add a connection between two nodes
 *
 * @param network Target network
 * @param from_id Source node ID
 * @param to_id Destination node ID
 * @param flow_fraction Fraction of flow [0,1]
 * @return 0 on success, -1 on error
 *
 * Complexity: O(1)
 */
int rtd_network_add_connection(ReactorNetwork *network, int from_id,
                                int to_id, double flow_fraction);

/**
 * @brief Set inlet and outlet nodes
 *
 * @param network Target network
 * @param inlet_id ID of inlet node
 * @param outlet_id ID of outlet node
 */
void rtd_network_set_terminals(ReactorNetwork *network, int inlet_id, int outlet_id);

/**
 * @brief Compute overall RTD of a series-path reactor network
 *
 * For nodes connected in series, the overall RTD is the
 * convolution of individual RTDs.
 *
 * E_overall = E1 * E2 * ... * En
 *
 * @param network Reactor network with series topology
 * @param n_points Number of output points
 * @return Overall RTD curve
 *
 * Complexity: O(N_nodes × n_points × N_convolution_passes)
 */
RtdCurve rtd_network_series_rtd(const ReactorNetwork *network, size_t n_points);

/**
 * @brief Compute overall RTD for a network with parallel branches
 *
 * For parallel paths, the overall RTD is the flow-weighted sum:
 * E_overall = Σ f_i · E_i(t)
 *
 * @param network Reactor network (topologically sorted)
 * @param n_points Number of output points
 * @return Overall RTD curve
 *
 * Complexity: O(N_paths × n_points)
 */
RtdCurve rtd_network_parallel_rtd(const ReactorNetwork *network, size_t n_points);

/**
 * @brief Compute overall RTD for general network topology
 *
 * Uses graph traversal to build the overall transfer function.
 * Handles series, parallel, recycle, and bypass configurations.
 *
 * Algorithm: Depth-first path enumeration with convolution for series
 * paths and weighted summation for parallel branches.
 *
 * @param network Reactor network
 * @param n_points Number of output points
 * @return Overall RTD curve
 *
 * Complexity: O(N_paths × n_points × max_path_length)
 */
RtdCurve rtd_network_compute_rtd(const ReactorNetwork *network, size_t n_points);

/**
 * @brief Validate network topology (connectivity, flow balance)
 *
 * Checks: inlet/outlet reachable, flow fractions sum to 1 at branches,
 * no disconnected nodes.
 *
 * @param network Reactor network to validate
 * @return 0 if valid, error code otherwise:
 *         1=disconnected, 2=flow_imbalance, 3=no_terminals,
 *         4=cycle_detected
 *
 * Complexity: O(N_nodes + N_connections)
 */
int rtd_network_validate(const ReactorNetwork *network);

/* ---------------------------------------------------------------------------
 * L7: Industrial Reactor Configurations
 * ------------------------------------------------------------------------- */

/**
 * @brief Build CSTR cascade network (common industrial configuration)
 *
 * N identical CSTRs in series, commonly used for:
 *   - Pharmaceutical continuous manufacturing
 *   - Polymerization reactors
 *   - Wastewater treatment basins
 *
 * @param n_cstrs Number of CSTRs
 * @param total_tau Total mean residence time [s]
 * @return Pre-built reactor network
 *
 * Complexity: O(n_cstrs)
 */
ReactorNetwork rtd_network_cstr_cascade(int n_cstrs, double total_tau);

/**
 * @brief Build PFR with recycle network
 *
 * Common in: ammonia synthesis, methanol production,
 * exothermic reactions requiring feed dilution.
 *
 * @param pfr_tau PFR residence time [s]
 * @param recycle_ratio R = Q_r/Q_f
 * @return Pre-built reactor network
 *
 * Complexity: O(1)
 */
ReactorNetwork rtd_network_pfr_recycle(double pfr_tau, double recycle_ratio);

/**
 * @brief Build CSTR + PFR series configuration
 *
 * Common when reaction has different optimal conditions for
 * different conversion ranges (e.g., autocatalytic reactions).
 *
 * @param cstr_tau CSTR residence time [s]
 * @param pfr_tau PFR residence time [s]
 * @return Pre-built reactor network
 *
 * Complexity: O(1)
 */
ReactorNetwork rtd_network_cstr_pfr_series(double cstr_tau, double pfr_tau);

/**
 * @brief Build parallel CSTR configuration with shared feed
 *
 * Used when multiple product grades are needed from same feed,
 * or for capacity expansion.
 *
 * @param n_parallel Number of parallel CSTRs
 * @param tau_per_cstr Residence time per CSTR [s]
 * @return Pre-built reactor network
 *
 * Complexity: O(n_parallel)
 */
ReactorNetwork rtd_network_parallel_cstrs(int n_parallel, double tau_per_cstr);

/**
 * @brief Build bypass configuration (fraction bypasses reactor)
 *
 * Models short-circuiting where part of the fluid passes through
 * the reactor and part bypasses it directly.
 *
 * @param reactor_type Type of reactor
 * @param reactor_tau Reactor residence time [s]
 * @param reactor_param Reactor model parameter
 * @param bypass_fraction Fraction of flow bypassing [0,0.5]
 * @return Pre-built reactor network
 *
 * Complexity: O(1)
 */
ReactorNetwork rtd_network_with_bypass(ReactorType reactor_type, double reactor_tau,
                                        double reactor_param, double bypass_fraction);

#ifdef __cplusplus
}
#endif

#endif /* RTD_NETWORKS_H */

#pragma once

// The merge history of CoreAlgorithmResult, as GWPruner reads it, is a contract between the core
// and the pruner. check_merge_history() states it: the golden corpus checks it on the histories
// the core produces, and the GW pruner tests check their hand-built histories with it, so that
// the pruner is unit tested on histories the core can produce.
//
//  * Clusters [0, n) are the nodes; the i-th phase-1 edge creates cluster n + i by merging the
//    two top-level clusters containing its endpoints (so the edges form a forest):
//    cluster_merged_into is that merge tree (kInvalidClusterId for the final top-level
//    clusters), and every merged cluster has exactly two children.
//  * edge_inactive_merge_event_ids gives each phase-1 edge whose merge was active-inactive the
//    index of its event (every other edge: kInvalidEventId), each event belonging to exactly one
//    edge. The event names the two clusters merged (active and inactive, which are the children
//    of the new cluster) and the endpoint of the edge in each of them.
//  * Merges into the cluster containing the root are never inactive-merge events.
//  * phase1_edge_data, when filled, repeats the endpoints, cost and event of each phase-1 edge.
//  * initial_node_filter: rooted, exactly the nodes of the root's final cluster; unrooted, whole
//    final clusters (those still active at the end).

#include "pcst_fast/pcst_interfaces.h"

#include <numeric>
#include <string>
#include <vector>

namespace cluster_approx {
namespace test_utils {

inline void check_merge_history(const GraphData& graph, const CoreAlgorithmResult& core,
                                std::vector<std::string>& errors) {
    auto fail = [&errors](const std::string& message) { errors.push_back("merge history: " + message); };
    const size_t n = graph.prizes.size();
    const size_t m = graph.edges.size();
    const size_t k = core.phase1_edges.size();
    const std::vector<ClusterId>& merged_into = core.cluster_merged_into;

    if (merged_into.size() != n + k) {
        fail("cluster_merged_into has " + std::to_string(merged_into.size()) + " clusters, expected " +
             std::to_string(n + k) + " (nodes + phase-1 edges)");
        return;
    }
    if (core.edge_inactive_merge_event_ids.size() != m) {
        fail("edge_inactive_merge_event_ids does not have one entry per edge");
        return;
    }
    if (core.initial_node_filter.size() != n) {
        fail("initial_node_filter does not have one entry per node");
        return;
    }
    const bool has_edge_data = !core.phase1_edge_data.empty();
    if (has_edge_data && core.phase1_edge_data.size() != k) fail("phase1_edge_data is not parallel to phase1_edges");

    std::vector<int> children(n + k, 0);
    for (size_t c = 0; c < n + k; ++c) {
        const ClusterId parent = merged_into[c];
        if (parent == kInvalidClusterId) continue;
        if (parent < static_cast<ClusterId>(n) || static_cast<size_t>(parent) >= n + k ||
                parent <= static_cast<ClusterId>(c)) {
            fail("cluster " + std::to_string(c) + " is merged into an invalid cluster " + std::to_string(parent));
            return;
        }
        ++children[parent];
    }
    for (size_t c = n; c < n + k; ++c) {
        if (children[c] != 2) fail("cluster " + std::to_string(c) + " has " + std::to_string(children[c]) + " children");
    }

    // Replays the merges: union-find over the nodes, with the current cluster of each set.
    std::vector<size_t> set_parent(n);
    std::iota(set_parent.begin(), set_parent.end(), size_t{0});
    std::vector<ClusterId> set_cluster(n);
    std::iota(set_cluster.begin(), set_cluster.end(), ClusterId{0});
    auto find = [&set_parent](size_t x) {
        while (set_parent[x] != x) x = set_parent[x] = set_parent[set_parent[x]];
        return x;
    };
    const NodeId root = graph.root;
    std::vector<uint8_t> event_used(core.inactive_merge_events.size(), 0);
    std::vector<uint8_t> is_phase1(m, 0);

    for (size_t i = 0; i < k; ++i) {
        const std::string edge_name = "phase-1 edge " + std::to_string(i);
        const EdgeId e = core.phase1_edges[i];
        if (e < 0 || static_cast<size_t>(e) >= m) {
            fail(edge_name + " has an invalid id");
            return;
        }
        is_phase1[e] = 1;
        const NodeId u = graph.edges[e].first;
        const NodeId v = graph.edges[e].second;
        const EventId event_id = core.edge_inactive_merge_event_ids[e];
        if (has_edge_data && core.phase1_edge_data.size() == k) {
            const Phase1EdgeData& data = core.phase1_edge_data[i];
            if (data.u != u || data.v != v || data.cost != graph.costs[e] || data.inactive_merge_event != event_id) {
                fail(edge_name + ": phase1_edge_data does not match the edge");
            }
        }
        const size_t su = find(static_cast<size_t>(u));
        const size_t sv = find(static_cast<size_t>(v));
        if (su == sv) {
            fail(edge_name + " (edge " + std::to_string(e) + ") joins a cluster to itself");
            return;
        }
        const ClusterId cu = set_cluster[su];
        const ClusterId cv = set_cluster[sv];
        const ClusterId created = static_cast<ClusterId>(n + i);
        if (merged_into[cu] != created || merged_into[cv] != created) {
            fail(edge_name + " (edge " + std::to_string(e) + ") does not create cluster " + std::to_string(created) +
                 " from the clusters of its endpoints");
        }
        const bool root_side = root != kInvalidNodeId && (find(static_cast<size_t>(root)) == su || find(static_cast<size_t>(root)) == sv);

        if (event_id != kInvalidEventId) {
            if (event_id < 0 || static_cast<size_t>(event_id) >= core.inactive_merge_events.size()) {
                fail(edge_name + " has an invalid inactive merge event");
            } else {
                if (event_used[event_id]) fail("inactive merge event " + std::to_string(event_id) + " belongs to two edges");
                event_used[event_id] = 1;
                const InactiveMergeEvent& event = core.inactive_merge_events[event_id];
                const bool active_is_u = event.active_cluster_index == cu && event.inactive_cluster_index == cv;
                const bool active_is_v = event.active_cluster_index == cv && event.inactive_cluster_index == cu;
                if (!active_is_u && !active_is_v) {
                    fail(edge_name + ": its inactive merge event does not name the two merged clusters");
                } else if (event.active_cluster_node != (active_is_u ? u : v) ||
                           event.inactive_cluster_node != (active_is_u ? v : u)) {
                    fail(edge_name + ": its inactive merge event does not name the endpoints of the edge");
                }
                if (root_side) fail(edge_name + ": a merge into the root cluster is an inactive merge event");
            }
        }

        set_parent[su] = sv;
        set_cluster[sv] = created;
    }

    for (size_t e = 0; e < m; ++e) {
        if (!is_phase1[e] && core.edge_inactive_merge_event_ids[e] != kInvalidEventId) {
            fail("edge " + std::to_string(e) + " is not a phase-1 edge but has an inactive merge event");
        }
    }
    for (size_t event = 0; event < event_used.size(); ++event) {
        if (!event_used[event]) fail("inactive merge event " + std::to_string(event) + " belongs to no edge");
    }

    // Good nodes: whole final clusters (rooted: exactly the root's).
    std::vector<int> good_state(n, -1);  // per final set: -1 unknown, else its good flag
    for (size_t x = 0; x < n; ++x) {
        const size_t s = find(x);
        const int good = core.initial_node_filter[x] ? 1 : 0;
        if (root != kInvalidNodeId) {
            const bool in_root_cluster = s == find(static_cast<size_t>(root));
            if (good != (in_root_cluster ? 1 : 0)) {
                fail("node " + std::to_string(x) + (good ? " is good but not" : " is not good but is") + " in the root cluster");
                return;
            }
        } else if (good_state[s] == -1) {
            good_state[s] = good;
        } else if (good_state[s] != good) {
            fail("the final cluster of node " + std::to_string(x) + " is only partly good");
            return;
        }
    }
}

}  // namespace test_utils
}  // namespace cluster_approx

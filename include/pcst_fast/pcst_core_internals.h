#pragma once

#include "pcst_fast/pcst_types.h"
#include <cstdint>

namespace cluster_approx {

// Pairing-heap node of an edge part (2 * num_edges in total), plus the part's flags. Values
// are stored relative to the `child_offset` of their ancestors (lazy offsets, as in the
// original pcst_fast). Exactly 32 bytes: the two parts of an edge share one cache line.
struct alignas(32) EdgePartNode {
    double value;           // pairing heap key (relative to the ancestors' child offsets)
    double child_offset;    // pending offset to add to every descendant
    int32_t sibling;        // next sibling (-1 if none)
    int32_t child;          // first child (-1 if none)
    int32_t left_up;        // previous sibling, or parent for a first child (-1 for a root)
    uint8_t deleted;
    uint8_t in_heap;
};

static_assert(sizeof(EdgePartNode) == 32);

// Per-edge data needed by an edge event, on 32 bytes: endpoints and cost (copied once from the
// input) and the value of each edge part at its next event.
struct alignas(32) EdgeRec {
    double cost;
    NodeId endpoint[2];
    double next_event_val[2];
};

static_assert(sizeof(EdgeRec) == 32);

// Cluster fields touched by every edge event (get_sum_on_edge_part and the event loop),
// packed into 32 bytes so that one cache line serves a lookup.
// `skip_up` doubles as the activity flag of a top-level cluster: a cluster that has been
// merged has a non-negative skip pointer and is never active.
struct ClusterHot {
    static constexpr ClusterId kTopInactive = -1;
    static constexpr ClusterId kTopActive = -2;

    double skip_sum;           // moat sum along the skip_up pointer
    double active_start_time;
    double moat;
    ClusterId skip_up;         // >= 0: skip pointer of a merged cluster; otherwise kTop*
    int32_t edge_parts_root;   // root of the cluster's pairing heap (-1 if empty)
};

static_assert(sizeof(ClusterHot) == 32);

// Cluster fields touched only by merges, growth events against inactive clusters and the final
// extraction, packed so that a merge touches one cache line per merged cluster.
struct ClusterCold {
    double active_end_time;
    double prize_sum;
    double subcluster_moat_sum;
    ClusterId merged_into;     // kInvalidClusterId for top-level clusters
    uint8_t contains_root;
};

static_assert(sizeof(ClusterCold) == 32);

}

#pragma once

#include "pcst_fast/pcst_types.h"
#include <cstdint>

namespace cluster_approx {

// Per-edge data: cost, endpoints, and the state of each edge part, encoded as
// (version << 2) | (in_heap << 1) | deleted. `in_heap` means that the part has a pending event
// (an entry of the event queue or of a parked list whose version matches).
struct alignas(32) EdgeRec {
    static constexpr uint32_t kDeleted = 1;
    static constexpr uint32_t kInHeap = 2;
    static constexpr uint32_t kVersionUnit = 4;

    double cost;
    NodeId endpoint[2];
    uint32_t state[2];
    uint32_t base_pauses[2];  // pause count on the part's path when its pending event was created
};

static_assert(sizeof(EdgeRec) == 32);

// Pending event of the queues: an edge part (`id` = part) or a cluster deactivation
// (`id` = cluster). `key` is the event time computed when the entry was created; for edge parts
// it assumed that the clusters containing the part keep growing. When a cluster pauses (it
// deactivates and is later merged back into an active cluster), the events of its parts are
// delayed by the pause. Pauses are accumulated along the merge tree like moats; the pause count
// and sum on the part's path when its pending event was created are kept per part
// (EdgeRec::base_pauses, base pause sums), so an entry is delayed when its path count changed.
// Stale entries (older versions of a part's event, merged clusters) are skipped when popped.
struct EventEntry {
    double key;
    int32_t id;
    uint32_t version;
};

static_assert(sizeof(EventEntry) == 16);

struct ParkedEntry {
    EventEntry entry;
    int32_t next;
};

// Cluster fields touched by edge events (path lookups), 32 bytes (two clusters per line).
// `skip_up` doubles as the activity flag of a top-level cluster: a cluster that has been
// merged has a non-negative skip pointer and is never active.
struct alignas(32) ClusterHot {
    static constexpr ClusterId kTopInactive = -1;
    static constexpr ClusterId kTopActive = -2;

    double skip_sum;           // moat sum along the skip_up pointer
    double skip_pause;         // pause sum along the skip_up pointer
    double start_or_moat;      // active: time the cluster started growing; inactive: its moat
    ClusterId skip_up;         // >= 0: skip pointer of a merged cluster; otherwise kTop*
    uint32_t skip_pauses;      // number of pauses along the skip_up pointer
};

static_assert(sizeof(ClusterHot) == 32);

// Cluster fields touched only by merges, inactive growth events and the final extraction.
struct ClusterCold {
    double prize_sum;
    double subcluster_moat_sum;
    double active_end_time;
    ClusterId merged_into;     // kInvalidClusterId for top-level clusters
    int32_t parked_head;       // events parked while the cluster is inactive (-1: none)
};

static_assert(sizeof(ClusterCold) == 32);

}

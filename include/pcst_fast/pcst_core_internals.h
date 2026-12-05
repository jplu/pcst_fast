#pragma once

#include "pcst_fast/pcst_types.h"
#include <cstdint>

namespace cluster_approx {

// Per-edge data: cost, endpoints, and the state of each edge part, encoded as
// (version << 3) | (twin << 2) | (in_heap << 1) | deleted. `in_heap` means that the part has a
// pending event (an entry of the event queue or of a parked list whose version matches).
// `twin` (second part of an edge only) means that this pending event has no entry of its own: it
// is carried by the queued entry of the first part, which has the same time (see EventEntry).
struct alignas(32) EdgeRec {
    static constexpr uint32_t kDeleted = 1;
    static constexpr uint32_t kInHeap = 2;
    static constexpr uint32_t kTwin = 4;
    static constexpr uint32_t kVersionUnit = 8;

    double cost;
    NodeId endpoint[2];
    uint32_t state[2];
    uint32_t base_pauses[2];  // pause count on the part's path when its pending event was created
};

static_assert(sizeof(EdgeRec) == 32);

// Pending event of the queues: an edge part (`id` = part) or a cluster deactivation
// (`id` = cluster). Simultaneous events are processed in `id` order (MonotoneRadixQueue).
// `key` is the event time computed when the entry was created; for edge parts
// it assumed that the clusters containing the part keep growing. When a cluster pauses (it
// deactivates and is later merged back into an active cluster), the events of its parts are
// delayed by the pause. Pauses are accumulated along the merge tree like moats; the pause count
// and sum on the part's path when its pending event was created are kept per part
// (EdgeRec::base_pauses, PCSTCoreAlgorithm::base_pause_), so an entry is delayed when its path
// count changed. A zero count means a zero sum: the sum is only stored for non-zero counts.
// Stale entries (older versions of a part's event, merged clusters) are skipped when popped.
//
// Twin entries: when both parts of an edge get pending events at the same time (the initial
// events of an edge between two growing nodes, and active-active growth events), only the first
// part's entry is queued, with kCarriesTwin set in `version`, and the second part is marked
// EdgeRec::kTwin. Processing the first part's event always gives the second part a new event or
// deletes it, so its own entry, which would come out right after (same key, next id), would only
// be popped stale. When the first part's event is not processed (stale, parked, delayed, root
// cluster), the second part's entry is pushed at that point, with the same key: the queue then
// holds exactly the entries it would have held, so the results do not change.
struct EventEntry {
    static constexpr uint32_t kCarriesTwin = 0x80000000u;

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
// The skip pointer of each cluster is kept apart, in PCSTCoreAlgorithm::up_: a non-negative
// value once the cluster has been merged, otherwise the state of the top-level cluster (one of
// the kTop* values below; a merged cluster is never active).
struct alignas(32) ClusterHot {
    static constexpr ClusterId kTopInactive = -1;
    static constexpr ClusterId kTopActive = -2;
    static constexpr ClusterId kTopRoot = -3;      // inactive top-level cluster containing the root
    // Inactive node deactivated at initialisation (zero prize): the pending events of its edge
    // parts are implicit (PCSTCoreAlgorithm::node_parts_) until it resumes.
    static constexpr ClusterId kTopImplicit = -4;

    double skip_sum;           // moat sum along the skip pointer
    double skip_pause;         // pause sum along the skip pointer
    double start_or_moat;      // active: time the cluster started growing; inactive: its moat
    int32_t unused;
    uint32_t skip_pauses;      // number of pauses along the skip pointer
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

#pragma once

#include <cstdint>

namespace cluster_approx {

// Counters of one run of PCSTCoreAlgorithm.
//
// The first group counts the events that are processed (as in the original pcst_fast). The
// second group counts the work that the event scheme of this implementation does on top of them,
// or avoids: entries popped without being processed, events parked or delayed, and the entries
// that twin entries and implicit parking never create.
struct Statistics {
    // Processed events.
    int64_t total_num_edge_events = 0;      // edge-part events processed (popped while current)
    int64_t num_deleted_edge_events = 0;    // ... of which found a deleted part
    int64_t num_merged_edge_events = 0;     // ... of which found both endpoints in one cluster
    int64_t total_num_merge_events = 0;     // ... of which merged two clusters (phase-1 edges)
    int64_t num_active_active_merge_events = 0;
    int64_t num_active_inactive_merge_events = 0;  // merges into the root cluster not included
    int64_t total_num_edge_growth_events = 0;      // ... of which rescheduled the edge
    int64_t num_active_active_edge_growth_events = 0;
    int64_t num_active_inactive_edge_growth_events = 0;
    int64_t num_cluster_events = 0;         // deactivations (including the zero-prize nodes)

    // Event queue entries not processed when popped.
    int64_t num_stale_entries = 0;        // superseded by a newer event of their part, or deleted
    int64_t num_root_dropped_entries = 0; // their part is in the root cluster: they never fire
    // Entries popped (or events scheduled) while their cluster was inactive: parked on it.
    int64_t num_parked_events = 0;
    // Entries whose path paused since they were created: pushed back, delayed by the pause.
    int64_t num_delayed_entries = 0;
    // Events pushed back when an inactive cluster is merged into an active one, explicitly
    // parked or (zero-prize nodes) implicit.
    int64_t num_resumed_events = 0;

    // Twin entries: events of second parts carried by the entry of the first part of their edge
    // (no entry of their own), and those that got their own entry because the carrying entry was
    // not processed. The difference is the number of entries avoided.
    int64_t num_twin_events = 0;
    int64_t num_released_twins = 0;

    // Implicit parking (zero-prize nodes deactivated at initialisation): nodes and edge parts
    // concerned (their events are never queued while the node is inactive), and the nodes that
    // resumed. Initial events towards such a node that are skipped (the growing side directly
    // gets the event the skipped one would have scheduled).
    int64_t num_implicit_nodes = 0;
    int64_t num_implicit_parts = 0;
    int64_t num_resumed_implicit_nodes = 0;
    int64_t num_skipped_initial_events = 0;

    // Calls f(name, value) for each counter, in declaration order.
    template <typename F>
    void for_each(F&& f) const {
        f("total_num_edge_events", total_num_edge_events);
        f("num_deleted_edge_events", num_deleted_edge_events);
        f("num_merged_edge_events", num_merged_edge_events);
        f("total_num_merge_events", total_num_merge_events);
        f("num_active_active_merge_events", num_active_active_merge_events);
        f("num_active_inactive_merge_events", num_active_inactive_merge_events);
        f("total_num_edge_growth_events", total_num_edge_growth_events);
        f("num_active_active_edge_growth_events", num_active_active_edge_growth_events);
        f("num_active_inactive_edge_growth_events", num_active_inactive_edge_growth_events);
        f("num_cluster_events", num_cluster_events);
        f("num_stale_entries", num_stale_entries);
        f("num_root_dropped_entries", num_root_dropped_entries);
        f("num_parked_events", num_parked_events);
        f("num_delayed_entries", num_delayed_entries);
        f("num_resumed_events", num_resumed_events);
        f("num_twin_events", num_twin_events);
        f("num_released_twins", num_released_twins);
        f("num_implicit_nodes", num_implicit_nodes);
        f("num_implicit_parts", num_implicit_parts);
        f("num_resumed_implicit_nodes", num_resumed_implicit_nodes);
        f("num_skipped_initial_events", num_skipped_initial_events);
    }
};

}

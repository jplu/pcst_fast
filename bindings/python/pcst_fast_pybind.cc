#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/logger.h"
#include "pcst_fast/pruning/no_pruner.h"
#include "pcst_fast/pruning/simple_pruner.h"
#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/strong_pruner.h"

#include <vector>
#include <utility>
#include <string>
#include <stdexcept>
#include <span>
#include <memory>
#include <map>
#include <limits>
#include <optional>

namespace py = pybind11;
using namespace cluster_approx;

// NumPy array taking over the buffer of `values` (no copy): a capsule owns the vector and frees
// it with the array.
template <typename T>
py::array_t<T> to_numpy(std::vector<T>&& values) {
    auto owner = std::make_unique<std::vector<T>>(std::move(values));
    const T* data = owner->data();
    const auto size = static_cast<py::ssize_t>(owner->size());
    py::capsule base(owner.get(), [](void* p) { delete static_cast<std::vector<T>*>(p); });
    owner.release();  // now owned by the capsule
    return py::array_t<T>(size, data, base);
}

LogLevel map_verbosity_to_log_level(int verbosity_level) {
    if (verbosity_level <= 0) return LogLevel::FATAL;
    if (verbosity_level == 1) return LogLevel::ERROR;
    if (verbosity_level == 2) return LogLevel::WARNING;
    if (verbosity_level == 3) return LogLevel::INFO;
    if (verbosity_level == 4) return LogLevel::DEBUG;
    return LogLevel::TRACE;
}

std::pair<py::array_t<NodeId>, py::array_t<EdgeId>> pcst_fast(
    py::object edges_obj,
    py::array_t<double, py::array::c_style> prizes,
    py::array_t<double, py::array::c_style> costs,
    NodeId root,
    int num_clusters,
    const std::string& pruning_method_str,
    int verbosity_level) {
    
    // Fast path: C-contiguous int32 arrays are used in place (zero copy, as before).
    // Anything else (int64 arrays, lists, non-contiguous) is converted once to int64 with
    // numpy 'safe' casting (floats/uint64 are rejected), range-checked, and narrowed to int32.
    using EdgesI32 = py::array_t<NodeId, py::array::c_style>;
    using EdgesI64 = py::array_t<int64_t, py::array::c_style>;
    std::optional<EdgesI32> edges32;
    std::optional<EdgesI64> edges64;
    if (EdgesI32::check_(edges_obj)) {
        edges32 = py::reinterpret_borrow<EdgesI32>(edges_obj);
    } else {
        EdgesI64 tmp = EdgesI64::ensure(edges_obj);
        if (!tmp) {
            throw py::type_error("Edges must be an integer array (or nested list) of shape (num_edges, 2).");
        }
        edges64 = std::move(tmp);
    }
    py::buffer_info edges_info = edges32 ? edges32->request() : edges64->request();
    py::buffer_info prizes_info = prizes.request();
    py::buffer_info costs_info = costs.request();

    if (edges_info.ndim != 2 || edges_info.shape[1] != 2) {
        throw std::invalid_argument("Edges array must be a 2D array with shape (num_edges, 2).");
    }
    if (prizes_info.ndim != 1) {
        throw std::invalid_argument("Prizes array must be a 1D array.");
    }
    if (costs_info.ndim != 1) {
        throw std::invalid_argument("Costs array must be a 1D array.");
    }

    size_t num_edges = edges_info.shape[0];
    size_t num_nodes = prizes_info.shape[0];

    if (static_cast<size_t>(costs_info.shape[0]) != num_edges) {
        throw std::invalid_argument("Number of costs must match the number of edges.");
    }

    // Any negative root selects the unrooted variant (documented behaviour, as in the original).
    if (root < 0) {
        root = kInvalidNodeId;
    }
    if (root != kInvalidNodeId && static_cast<size_t>(root) >= num_nodes) {
        throw std::out_of_range("Root node index " + std::to_string(root) +
                                " is out of range [0, " + std::to_string(num_nodes) + ").");
    }

    int target_num_active_clusters = num_clusters;
    if (root != kInvalidNodeId) {
        if (num_clusters != 1) {
            throw std::invalid_argument("For rooted problems (root != -1), num_clusters must be 1.");
        }
        target_num_active_clusters = 0;
    } else {
        if (num_clusters < 1) {
            throw std::invalid_argument("For unrooted problems (root = -1), num_clusters must be at least 1.");
        }
    }

    PruningMethod pruning_method = parse_pruning_method(pruning_method_str);
    if (pruning_method == PruningMethod::kUnknown) {
        throw std::invalid_argument("Unknown pruning method: " + pruning_method_str +
                                    ". Valid options are: 'none', 'simple', 'gw', 'strong'.");
    }

    StderrLogger logger(map_verbosity_to_log_level(verbosity_level));
    logger.log(LogLevel::INFO, "pcst_fast pybind called. Root: {}, Target Clusters: {}, Pruning: {}, Verbosity: {}",
               root, num_clusters, pruning_method_str, verbosity_level);

    std::vector<std::pair<NodeId, NodeId>> converted_edges;
    const NodeId* edges_ptr = nullptr;
    if (edges32) {
        edges_ptr = static_cast<const NodeId*>(edges_info.ptr);
    } else {
        const auto* src = static_cast<const int64_t*>(edges_info.ptr);
        converted_edges.resize(num_edges);
        constexpr int64_t kMax = std::numeric_limits<NodeId>::max();
        for (size_t i = 0; i < num_edges; ++i) {
            const int64_t u = src[2 * i], v = src[2 * i + 1];
            if (u < 0 || u > kMax || v < 0 || v > kMax) {
                throw std::out_of_range("Edge " + std::to_string(i) + " has an endpoint outside the int32 range.");
            }
            converted_edges[i] = {static_cast<NodeId>(u), static_cast<NodeId>(v)};
        }
        edges_ptr = reinterpret_cast<const NodeId*>(converted_edges.data());
    }
    auto* prizes_ptr = static_cast<double*>(prizes_info.ptr);
    auto* costs_ptr = static_cast<double*>(costs_info.ptr);

    auto edges_span = std::span<const std::pair<NodeId, NodeId>>(
                          reinterpret_cast<const std::pair<NodeId, NodeId>*>(edges_ptr), num_edges);
    auto prizes_span = std::span<const double>(prizes_ptr, num_nodes);
    auto costs_span = std::span<const double>(costs_ptr, num_edges);

    GraphData graph {
        .edges = edges_span,
        .prizes = prizes_span,
        .costs = costs_span,
        .root = root
    };

    PruningResult final_result;

    // Enclosing heavy CPU computations in a tight scope to safely release Python's GIL.
    // Python APIs (like NumPy array instantiations) are excluded from this block.
    {
        py::gil_scoped_release release;

        PCSTCoreAlgorithm core_algo(graph, target_num_active_clusters, &logger);
        CoreAlgorithmResult core_result = core_algo.run();

        std::unique_ptr<IPruner> pruner;
        switch (pruning_method) {
        case PruningMethod::kNone:
            pruner = std::make_unique<pruning::NoPruner>();
            break;
        case PruningMethod::kSimple:
            pruner = std::make_unique<pruning::SimplePruner>();
            break;
        case PruningMethod::kGW:
            pruner = std::make_unique<pruning::GWPruner>();
            break;
        case PruningMethod::kStrong:
            pruner = std::make_unique<pruning::StrongPruner>();
            break;
        default:
            throw std::logic_error("Invalid pruning method reached switch statement.");
        }

        PruningInput pruning_input {
            .graph = graph,
            .core_result = core_result,
            .logger = &logger
        };

        logger.log(LogLevel::INFO, "Core algorithm finished. Running {} pruner.", pruning_method_str);
        final_result = pruner->prune(pruning_input);
    } // GIL is automatically re-acquired here

    logger.log(LogLevel::INFO, "Pruning finished. Result: {} nodes, {} edges.",
               final_result.nodes.size(), final_result.edges.size());

    return std::make_pair(to_numpy(std::move(final_result.nodes)), to_numpy(std::move(final_result.edges)));
}

PYBIND11_MODULE(pcst_fast, m) {
    m.doc() = R"pbdoc(
        Pybind11 bindings for the pcst_fast C++ library.

        Provides a fast implementation for solving the Prize-Collecting Steiner
        Forest (PCSF) problem, also known as the Prize-Collecting Steiner Tree (PCST)
        problem when rooted or seeking a single tree. Uses a growth-based algorithm
        with different pruning strategies.
    )pbdoc";

    m.def("pcst_fast",
          &pcst_fast,
          py::arg("edges"),
          py::arg("prizes"),
          py::arg("costs"),
          py::arg("root"),
          py::arg("num_clusters"),
          py::arg("pruning"),
          py::arg("verbosity_level") = 0,
          R"pbdoc(
        Runs the Prize-Collecting Steiner Forest algorithm (Fast C++ Implementation).
        Releases the Python Global Interpreter Lock (GIL) during C++ execution.

        Finds a forest (or tree if rooted) connecting subsets of terminals (nodes with
        positive prizes) that maximizes the total prize of connected terminals minus
        the total cost of edges used, subject to constraints on the number of trees
        and potentially requiring a specific root node.

        Args:
            edges (numpy.ndarray[int32 or int64] or nested list): Array of shape (num_edges, 2)
                                           listing undirected edges using 0-based node indices.
                                           C-contiguous np.int32 arrays are used without copying;
                                           other integer inputs are converted (indices must fit in int32).
            prizes (numpy.ndarray[float64]): Array of shape (num_nodes,) listing non-negative node prizes.
                                             Must be C-contiguous.
            costs (numpy.ndarray[float64]): Array of shape (num_edges,) listing non-negative edge costs.
                                            Must be C-contiguous.
            root (int): The root node index for the rooted variant (PCSTree).
                        Use -1 or any negative value for the unrooted variant (PCSForest).
                        Must be less than num_nodes if non-negative.
            num_clusters (int): The target number of trees (connected components) in the output forest.
                                For the rooted variant (root >= 0), this must be 1 (a ValueError is
                                raised otherwise): the result is a single tree containing the root.
                                For the unrooted variant (root < 0), this must be positive.
            pruning (str): The pruning method to apply after the main algorithm phase to potentially
                           improve the solution quality or enforce structure.
                           Options: "none", "simple", "gw", "strong".
            verbosity_level (int, optional): Controls the maximum level of messages printed by the C++ module.
                                             Higher values show more detail. Defaults to 0 (FATAL).
                                              0: FATAL
                                              1: ERROR
                                              2: WARNING
                                              3: INFO
                                              4: DEBUG
                                              5: TRACE
                                             Messages are written to the process's C-level stderr
                                             (not through Python's sys.stderr, so they do not show up
                                             in Jupyter notebook cells).

        Returns:
            tuple[numpy.ndarray[int32], numpy.ndarray[int32]]: A pair containing:
                - nodes: A 1D numpy array of selected node indices (int32) present in the solution forest.
                - edges: A 1D numpy array of selected edge indices (int32), corresponding to the
                         indices in the input "costs" and "edges" arrays, forming the solution forest.
                The arrays are not guaranteed to be sorted (sort them with numpy.sort if needed).
                They hold the C++ results directly (no copy). Events that happen at exactly the
                same time are processed in edge index order, so the result is deterministic.

        Raises:
            TypeError: If edges is not an integer array or nested list of integers.
            ValueError: If input arrays have incorrect shapes or dimensions; if num_clusters
                        is invalid for the rooted/unrooted case; if costs/prizes are negative or NaN;
                        or if the pruning string is not recognized.
            IndexError: If node indices in "edges" or the "root" index are out of the valid range [0, num_nodes)
                        (including indices that do not fit in a 32-bit signed integer).
            RuntimeError: If the underlying C++ algorithm encounters an internal error or fails to run successfully. Check logged output.
        )pbdoc"
         );

#ifdef VERSION_INFO
#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)
    m.attr("__version__") = MACRO_STRINGIFY(VERSION_INFO);
#else
    m.attr("__version__") = "dev";
#endif

    // No custom exception translator: pybind11's default one already maps
    // std::invalid_argument -> ValueError, std::out_of_range -> IndexError and
    // std::runtime_error -> RuntimeError. A translator registered with
    // py::register_exception_translator is process-wide and would also hijack the
    // exceptions (KeyError, StopIteration, ...) of every other pybind11 module.
}
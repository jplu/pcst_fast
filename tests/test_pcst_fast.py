"""Python-level tests for the pcst_fast extension.

Standard unittest (pytest collects them too); they need numpy, like the module itself. From the
repository root, ``make test`` builds the module for $(PYTHON) and runs them (``make
test_python``); by hand, with the module importable:
    python -m unittest discover -s tests
"""
import gc
import logging
import unittest

import numpy as np
import numpy.testing as npt

import pcst_fast

EDGES = [[0, 1], [0, 3], [1, 2], [1, 3], [2, 3]]
PRIZES = np.array([5.0, 1.0, 5.0, 6.0])
COSTS = np.array([1.0, 10.0, 1.0, 3.0, 1.0])


class InputTest(unittest.TestCase):

    def test_edge_input_types_give_same_result(self):
        ref_nodes, ref_edges = pcst_fast.pcst_fast(np.array(EDGES, dtype=np.int32), PRIZES, COSTS, 0, 1, "strong", 0)
        for name, edges in [
            ("int64 array", np.array(EDGES, dtype=np.int64)),    # README example / numpy default dtype
            ("int32 array", np.array(EDGES, dtype=np.int32)),    # zero-copy fast path
            ("nested list", EDGES),
            ("Fortran order", np.asfortranarray(np.array(EDGES))),  # non C-contiguous
        ]:
            with self.subTest(edges=name):
                nodes, out_edges = pcst_fast.pcst_fast(edges, PRIZES, COSTS, 0, 1, "strong", 0)
                npt.assert_array_equal(np.sort(nodes), np.sort(ref_nodes))
                npt.assert_array_equal(np.sort(out_edges), np.sort(ref_edges))

    def test_float_edges_rejected_with_type_error(self):
        with self.assertRaises(TypeError):
            pcst_fast.pcst_fast(np.array([[0.0, 1.0]]), [1.0, 1.0], [1.0], -1, 1, "none")

    def test_out_of_range_edges_rejected(self):
        for bad in ([[0, 2**40]], [[0, -1]]):
            with self.subTest(edges=bad), self.assertRaises(IndexError):
                pcst_fast.pcst_fast(np.array(bad, dtype=np.int64), [1.0, 1.0], [1.0], -1, 1, "none")

    def test_nan_inputs_rejected(self):
        for prizes, costs in (([1.0, np.nan], [1.0]), ([1.0, 1.0], [np.nan])):
            with self.subTest(prizes=prizes, costs=costs), self.assertRaises(ValueError):
                pcst_fast.pcst_fast([[0, 1]], prizes, costs, -1, 1, "none")

    def test_any_negative_root_means_unrooted(self):
        args = ([[0, 1], [1, 2]], [0.0, 5.0, 6.0], [3.0, 4.0])
        for root in (-1, -2, -100):
            with self.subTest(root=root):
                nodes, edges = pcst_fast.pcst_fast(*args, root, 1, "none")
                npt.assert_array_equal(np.sort(nodes), [1, 2])
                npt.assert_array_equal(np.sort(edges), [1])


class ResultTest(unittest.TestCase):

    def test_rooted_gw_keeps_root(self):
        nodes, edges = pcst_fast.pcst_fast([[0, 1], [1, 2]], [0.0, 10.0, 10.0], [1.0, 4.0], 0, 1, "gw")
        npt.assert_array_equal(np.sort(nodes), [0, 1, 2])
        npt.assert_array_equal(np.sort(edges), [0, 1])

    def test_infinite_prize_does_not_crash(self):
        nodes, edges = pcst_fast.pcst_fast([[0, 1]], [0.0, 2.0, np.inf], [1.0], 0, 1, "gw")
        npt.assert_array_equal(np.sort(nodes), [0, 1])
        npt.assert_array_equal(edges, [0])

    def test_simultaneous_events_go_to_the_smallest_edge_index(self):
        # Nodes 1 and 2 merge at time 1 (edge 0); edges 1 and 2 then both become tight at time 3,
        # each joining that cluster to the root: the edge with the smallest index is kept.
        for edges_in, expected in (([[1, 2], [0, 2], [0, 1]], [0, 1]), ([[1, 2], [0, 1], [0, 2]], [0, 1])):
            with self.subTest(edges=edges_in):
                nodes, edges = pcst_fast.pcst_fast(edges_in, [0.0, 10.0, 10.0], [2.0, 3.0, 3.0], 0, 1, "none")
                npt.assert_array_equal(np.sort(edges), expected)
                npt.assert_array_equal(np.sort(nodes), [0, 1, 2])


class OutputArrayTest(unittest.TestCase):
    """The output arrays use the buffers of the C++ results (no copy)."""

    def test_outputs_are_one_dimensional_int32_arrays(self):
        for pruning in ("none", "simple", "gw", "strong"):
            with self.subTest(pruning=pruning):
                for array in pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, pruning):
                    self.assertIsInstance(array, np.ndarray)
                    self.assertEqual(array.dtype, np.int32)
                    self.assertEqual(array.ndim, 1)
                    self.assertTrue(array.flags.c_contiguous)
                    self.assertTrue(array.flags.writeable)

    def test_outputs_outlive_the_call_and_are_independent(self):
        results = [pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, 0, 1, "none") for _ in range(3)]
        gc.collect()
        expected_nodes = np.sort(results[0][0])
        results[0][0][:] = -1  # each call has its own buffers
        for nodes, edges in results[1:]:
            npt.assert_array_equal(np.sort(nodes), expected_nodes)
            self.assertEqual(len(edges), len(results[0][1]))
        views = [nodes[1:] for nodes, _ in results]  # views keep the buffers alive
        del results
        gc.collect()
        for view in views[1:]:
            npt.assert_array_equal(view, views[1])

    def test_empty_outputs(self):
        nodes, edges = pcst_fast.pcst_fast(np.zeros((0, 2), dtype=np.int64), [0.0], [], -1, 1, "gw")
        self.assertEqual(edges.dtype, np.int32)
        self.assertEqual(edges.shape, (0,))
        self.assertEqual(nodes.dtype, np.int32)


class LoggerTest(unittest.TestCase):
    """Messages can go to a Python logger instead of the C-level stderr."""

    def test_messages_go_to_the_logger(self):
        logger = logging.getLogger("pcst_fast.test.info")
        logger.setLevel(logging.INFO)
        with self.assertLogs(logger, level=logging.INFO) as captured:
            nodes, edges = pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "strong", logger=logger)
        messages = [record.getMessage() for record in captured.records]
        self.assertIn("Applying StrongPruning strategy.", messages)
        self.assertTrue(any(m.startswith("Pruning finished.") for m in messages))
        self.assertEqual({record.levelno for record in captured.records}, {logging.INFO})
        ref_nodes, ref_edges = pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "strong")
        npt.assert_array_equal(nodes, ref_nodes)
        npt.assert_array_equal(edges, ref_edges)

    def test_only_enabled_levels_are_sent(self):
        # (assertLogs sets the logger's level itself: a handler records what the logger lets through.)
        class Records(logging.Handler):
            def __init__(self):
                super().__init__(level=logging.NOTSET)
                self.levels = []

            def emit(self, record):
                self.levels.append(record.levelno)

        logger = logging.getLogger("pcst_fast.test.levels")
        logger.propagate = False
        handler = Records()
        logger.addHandler(handler)
        try:
            for level, expected in ((logging.DEBUG, {logging.DEBUG, logging.INFO}),
                                    (logging.INFO, {logging.INFO}),
                                    (logging.WARNING, set())):
                with self.subTest(level=logging.getLevelName(level)):
                    handler.levels.clear()
                    logger.setLevel(level)
                    pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "simple", logger=logger)
                    self.assertEqual(set(handler.levels), expected)
        finally:
            logger.removeHandler(handler)

    def test_errors_are_logged_before_the_exception(self):
        logger = logging.getLogger("pcst_fast.test.error")
        logger.setLevel(logging.ERROR)
        with self.assertLogs(logger, level=logging.ERROR) as captured, self.assertRaises(ValueError):
            pcst_fast.pcst_fast([[0, 1]], [1.0, -1.0], [1.0], -1, 1, "none", logger=logger)
        self.assertIn("negative", captured.records[0].getMessage())

    def test_logger_exception_is_raised_after_the_call(self):
        class FailingLogger:
            def isEnabledFor(self, level):
                return True

            def log(self, level, message):
                raise KeyError("logger failure")

        with self.assertRaises(KeyError):
            pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "gw", logger=FailingLogger())

    def test_invalid_logger_rejected(self):
        with self.assertRaises(TypeError):
            pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "gw", logger="stderr")


class StatisticsTest(unittest.TestCase):

    def test_statistics_returned_on_request(self):
        result = pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "none", return_statistics=True)
        self.assertEqual(len(result), 3)
        nodes, edges, stats = result
        self.assertIsInstance(stats, dict)
        for name in ("total_num_edge_events", "total_num_merge_events", "num_cluster_events",
                     "num_stale_entries", "num_twin_events", "num_implicit_nodes"):
            self.assertIn(name, stats)
        self.assertTrue(all(isinstance(value, int) and value >= 0 for value in stats.values()))
        # Without pruning, the edges are the phase-1 edges: one per merge.
        self.assertEqual(stats["total_num_merge_events"], len(edges))
        self.assertEqual(stats["num_active_active_merge_events"] + stats["num_active_inactive_merge_events"],
                         stats["total_num_merge_events"])

    def test_zero_prize_nodes_are_counted(self):
        _, _, stats = pcst_fast.pcst_fast([[0, 1], [1, 2]], [5.0, 0.0, 5.0], [1.0, 1.0], -1, 1, "gw",
                                          return_statistics=True)
        self.assertEqual(stats["num_implicit_nodes"], 1)
        self.assertEqual(stats["num_resumed_implicit_nodes"], 1)

    def test_default_returns_two_arrays(self):
        self.assertEqual(len(pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "none")), 2)

    def test_new_options_are_keyword_only(self):
        with self.assertRaises(TypeError):
            pcst_fast.pcst_fast(EDGES, PRIZES, COSTS, -1, 1, "none", 0, None)


if __name__ == "__main__":
    unittest.main()

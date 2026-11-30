"""Python-level tests for the pcst_fast extension.

Standard unittest (pytest collects them too); they need numpy, like the module itself. From the
repository root, ``make test`` builds the module for $(PYTHON) and runs them (``make
test_python``); by hand, with the module importable:
    python -m unittest discover -s tests
"""
import gc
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


if __name__ == "__main__":
    unittest.main()

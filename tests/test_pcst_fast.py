"""Python-level tests for the pcst_fast extension (run with: python -m pytest tests/)."""
import numpy as np
import numpy.testing as npt
import pytest

import pcst_fast

EDGES = [[0, 1], [0, 3], [1, 2], [1, 3], [2, 3]]
PRIZES = np.array([5.0, 1.0, 5.0, 6.0])
COSTS = np.array([1.0, 10.0, 1.0, 3.0, 1.0])


@pytest.mark.parametrize("edges", [
    np.array(EDGES, dtype=np.int64),            # README example / numpy default dtype
    np.array(EDGES, dtype=np.int32),            # zero-copy fast path
    EDGES,                                      # nested list
    np.asfortranarray(np.array(EDGES)),         # non C-contiguous
])
def test_edge_input_types_give_same_result(edges):
    nodes, out_edges = pcst_fast.pcst_fast(edges, PRIZES, COSTS, 0, 1, "strong", 0)
    ref_nodes, ref_edges = pcst_fast.pcst_fast(np.array(EDGES, dtype=np.int32), PRIZES, COSTS, 0, 1, "strong", 0)
    npt.assert_array_equal(np.sort(nodes), np.sort(ref_nodes))
    npt.assert_array_equal(np.sort(out_edges), np.sort(ref_edges))


def test_float_edges_rejected_with_type_error():
    with pytest.raises(TypeError):
        pcst_fast.pcst_fast(np.array([[0.0, 1.0]]), [1.0, 1.0], [1.0], -1, 1, "none")


@pytest.mark.parametrize("bad", [[[0, 2**40]], [[0, -1]]])
def test_out_of_range_edges_rejected(bad):
    with pytest.raises(IndexError):
        pcst_fast.pcst_fast(np.array(bad, dtype=np.int64), [1.0, 1.0], [1.0], -1, 1, "none")


def test_rooted_gw_keeps_root():
    nodes, edges = pcst_fast.pcst_fast([[0, 1], [1, 2]], [0.0, 10.0, 10.0], [1.0, 4.0], 0, 1, "gw")
    npt.assert_array_equal(np.sort(nodes), [0, 1, 2])
    npt.assert_array_equal(np.sort(edges), [0, 1])


def test_infinite_prize_does_not_crash():
    nodes, edges = pcst_fast.pcst_fast([[0, 1]], [0.0, 2.0, np.inf], [1.0], 0, 1, "gw")
    npt.assert_array_equal(np.sort(nodes), [0, 1])
    npt.assert_array_equal(edges, [0])


def test_any_negative_root_means_unrooted():
    args = ([[0, 1], [1, 2]], [0.0, 5.0, 6.0], [3.0, 4.0])
    for root in (-1, -2, -100):
        nodes, edges = pcst_fast.pcst_fast(*args, root, 1, "none")
        npt.assert_array_equal(np.sort(nodes), [1, 2])
        npt.assert_array_equal(np.sort(edges), [1])


@pytest.mark.parametrize("prizes,costs", [([1.0, np.nan], [1.0]), ([1.0, 1.0], [np.nan])])
def test_nan_inputs_rejected(prizes, costs):
    with pytest.raises(ValueError):
        pcst_fast.pcst_fast([[0, 1]], prizes, costs, -1, 1, "none")

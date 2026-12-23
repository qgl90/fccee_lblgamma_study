import awkward as ak
import numpy as np

from kstar_generated_census import MODES, buffers, count_chains
from kstar_generated_channel_order import ordered_origin


def test_census_counts_conjugates_terminal_copies_and_extra_daughters_separately():
    pdgs = ak.Array([
        [511, -511, -313, 22, -321, 211, 531, -313, 22, -321, 211],
        [511, 313, 22, 22, 321, -211, -511, 1, -3, 22],
        [-511, 313, 22, 311, 111],
    ])
    daughters = [
        [[1], [2, 3], [4, 5], [], [], [], [7, 8], [9, 10], [], [], []],
        [[1, 2, 3], [4, 5], [], [], [], [], [7, 8, 9], [], [], []],
        [[1, 2], [3, 4], [], [], []],
    ]
    lo, hi, local_links = [], [], []
    for event in daughters:
        a, b, l = [], [], []
        for ds in event:
            a.append(len(l))
            l.extend(ds)
            b.append(len(l))
        lo.append(a)
        hi.append(b)
        local_links.append(l)
    pdg, offsets = buffers(pdgs)
    links, link_offsets = buffers(ak.Array(local_links))
    counts, rare = count_chains(pdg, offsets, buffers(ak.Array(lo))[0], buffers(ak.Array(hi))[0], links, link_offsets)
    plus = dict(zip(MODES, counts[0, 0], strict=True))
    minus = dict(zip(MODES, counts[0, 1], strict=True))
    assert plus["terminal"] == 1
    assert minus["terminal"] == 3
    assert plus["extra_daughters_visible_Kstar_gamma"] == 1
    assert minus["direct_partons_gamma"] == 1
    assert minus["direct_Kstar_gamma"] == 2
    assert minus["direct_visible_Kstar_gamma"] == 1
    assert counts[2, 0, MODES.index("direct_visible_Kstar_gamma")] == 1
    assert rare == [(0, 1, -511, -313, True, True), (0, 6, 531, -313, True, True),
                    (1, 0, 511, 313, False, True), (2, 0, -511, 313, True, False)]


def test_origin_uses_stored_daughter_order_and_rejects_invalid_indices():
    p = np.array([-511, 22, -313, -313, 22])
    b = [0, 2, 2, 2, 2]
    e = [2, 2, 2, 2, 2]
    assert ordered_origin(p, b, e, [1, 2], 0, -313) == "photon_first"
    assert ordered_origin(p, b, e, [3, 4], 0, -313) == "Kstar_first"
    assert ordered_origin(p, b, e, [2, 4], 0, -313) == "unresolved_order"

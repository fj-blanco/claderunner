"""Small, synthetic panels. No network or reference downloads."""

import unittest

from tools.catalogue import Panel, reconcile


def panel(markers, positions=(), filtered=()):
    return Panel(markers, {
        "37": {"positions": positions, "markers": filtered},
        "38": {"positions": [], "markers": []},
    })


class CatalogueTests(unittest.TestCase):
    def join(self, ft, yf):
        return reconcile(ft, yf, {37: "ACGT", 38: "TGCA"})

    def test_complementary_assemblies(self):
        ft = panel({"X": ("0", "4AG")})
        yf = panel({"Y/X": ("1AG", "0")})
        self.join(ft, yf)
        self.assertEqual(ft.additions, {("X", 0): ("1AG", "Y/X")})
        self.assertEqual(yf.additions, {("Y/X", 1): ("4AG", "X")})
        self.assertEqual(ft.markers["X"], ("0", "4AG"))
        self.assertEqual(yf.markers["Y/X"], ("1AG", "0"))

    def test_one_to_many_in_either_direction(self):
        for left, right in [(0, 1), (1, 0)]:
            panels = [
                panel({"X/Y": ("1AT", "0")}),
                panel({"X": ("0", "1AT"), "Y": ("0", "4AT")}),
            ]
            self.join(panels[left], panels[right])
            self.assertFalse(any(p.additions for p in panels))

    def test_conflict_on_one_build_vetoes_both(self):
        for conflicting in ("4AT", "1TA", "1TC"):
            ft = panel({"X": ("1AT", "1AT")})
            yf = panel({"X": ("0", conflicting)})
            self.assertEqual(self.join(ft, yf), {"conflict": 1})
            self.assertFalse(yf.additions)

    def test_rejected_claims_and_occupied_positions_stay_blocked(self):
        ft = panel({"X": ("1AC", "0")})
        for yf in (
            panel({"X": ("0", "0")}, filtered=["X"]),
            panel({"X": ("0", "0")}, positions=[1]),
            panel({"X": ("0", "0"), "Z": ("1AC", "0")}),
        ):
            self.join(ft, yf)
            self.assertFalse(yf.additions)

    def test_exact_name_and_reference_base_required(self):
        ft = panel({"X": ("1GT", "0"), "M2": ("2CT", "0")})
        yf = panel({"X": ("0", "0"), "M20": ("0", "0")})
        self.assertEqual(self.join(ft, yf), {"reference_mismatch": 1})
        self.assertFalse(yf.additions)

    def test_duplicate_native_identity_is_an_error(self):
        with self.assertRaises(ValueError):
            panel({"X": ("1AT", "0"), "X/Y": ("2CT", "0")})
        with self.assertRaises(ValueError):
            panel({"X": ("1AT", "0"), "Z": ("1GA", "0")})

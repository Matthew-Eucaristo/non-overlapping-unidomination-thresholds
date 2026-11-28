import math
import unittest

import verify as V


class TestNonOverlappingUnidomination(unittest.TestCase):
    def test_er_q_small(self):
        for q in (2, 3):
            n, adj, iso, non_iso = V.build_ER_q(q)
            self.assertEqual(n, q * q + q + 1)
            self.assertTrue(V.is_connected(n, adj))
            self.assertEqual(len(iso), q + 1)
            self.assertEqual(len(non_iso), q * q)
            self.assertEqual(V.exact_ud_plus_bruteforce(n, adj), q + 2)

    def test_sharp_split_family(self):
        for k in range(1, 6):
            n, adj = V.build_sharp_split_Fk(k)
            self.assertTrue(V.is_connected(n, adj))
            self.assertTrue(V.is_split_graph(n, adj, k))
            val = V.exact_ud_plus_bruteforce(n, adj)
            self.assertEqual(val, 2 * k - 1)
            self.assertEqual(val, math.ceil(2 * math.sqrt(n) - 1))

    def test_connected_H_small_formula(self):
        # Verify exact formula ud_+^*(H) = ud_+^*(G_0) + q + t + 5 on p=7, q=2, t=5
        if not V.HAS_SCIPY:
            self.skipTest("SciPy not installed")
        X, C_yes = V.build_rx3c_yes(7)
        n, adj = V.build_connected_H(X, C_yes, 2, 5)
        self.assertTrue(V.is_connected(n, adj))
        self.assertEqual(V.exact_ud_plus_milp(n, adj), 4 * 7 + 2 + 5 + 5)

        X, C_no = V.build_rx3c_no(7)
        n2, adj2 = V.build_connected_H(X, C_no, 2, 5)
        self.assertLessEqual(V.exact_ud_plus_milp(n2, adj2), 4 * 7 + 2 + 5 + 1)

    def test_split_reduction_small(self):
        if not V.HAS_SCIPY:
            self.skipTest("SciPy not installed")
        X, C_yes = V.build_rx3c_yes(7)
        n, adj, K, T = V.build_split_reduction(X, C_yes, 3, 1)
        self.assertTrue(V.is_connected(n, adj))
        self.assertTrue(V.is_split_graph(n, adj, K))
        self.assertEqual(V.exact_ud_plus_milp(n, adj), T)
        self.assertGreaterEqual(T, 3.0 * math.sqrt(n))

        X, C_no = V.build_rx3c_no(7)
        n2, adj2, K2, T2 = V.build_split_reduction(X, C_no, 3, 1)
        self.assertEqual(n, n2)
        ud_no = V.exact_ud_plus_milp(n2, adj2)
        self.assertLessEqual(ud_no, T2 - 2)
        self.assertLess(ud_no, 3.0 * math.sqrt(n2))


if __name__ == "__main__":
    unittest.main()

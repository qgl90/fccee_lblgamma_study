import math
import unittest

from kinematics import corrected_mass, massless_solutions, rest_energy


class DirectionalKinematics(unittest.TestCase):
    def test_two_physical_solutions_include_known_boost(self):
        mass = 5.
        beta = .9
        gamma = 1 / math.sqrt(1 - beta**2)
        vis = (gamma * (4 + beta * .6), .8, 0., gamma * (.6 + beta * 4))
        solutions = massless_solutions(vis, (0., 0., 4.), mass)
        self.assertEqual(len(solutions), 2)
        self.assertTrue(any(math.isclose(p[3], beta * gamma * mass) for p in solutions))
        self.assertLess(corrected_mass(vis, (0., 0., 1.)), mass)
        for p in solutions:
            self.assertAlmostEqual(p[0]**2 - p[3]**2, mass**2)
            self.assertAlmostEqual((p[0] - vis[0])**2 - sum((x-y)**2 for x,y in zip(p[1:],vis[1:])), 0.)
        self.assertAlmostEqual(rest_energy(vis, (gamma * mass, 0., 0., beta * gamma * mass)), 4.)

    def test_wrong_direction_above_corrected_mass(self):
        vis = (7., 6., 0., 0.)
        direction = (0., 0., 1.)
        self.assertEqual(corrected_mass(vis, direction), 13.)
        self.assertEqual(massless_solutions(vis, direction), ())

    def test_endpoint_single_root(self):
        p = massless_solutions((5., 1.5, 0., 4.), (0., 0., 1.), 4.5)
        self.assertEqual(len(p), 1)
        self.assertAlmostEqual(p[0][3], 6.)

    def test_massless_collinear_limit(self):
        p, = massless_solutions((10., 0., 0., 10.), (0., 0., 1.), 4.)
        self.assertAlmostEqual(p[0], 10.4)
        self.assertAlmostEqual(p[3], 9.6)

    def test_wrong_flight_sign_does_not_create_a_solution(self):
        self.assertEqual(massless_solutions((10., 0., 0., 10.), (0., 0., -1.), 4.), ())


if __name__ == '__main__':
    unittest.main()

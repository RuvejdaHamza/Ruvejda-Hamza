import unittest

from hp_folding.optimizer_3d import (
    ProteinStructure3D,
    calculate_energy_3d,
    run_3d_algorithm,
    validate_structure_3d,
)


class Optimizer3DTests(unittest.TestCase):
    def test_energy_counts_nonconsecutive_contacts_in_cubic_lattice(self):
        square_chain = ProteinStructure3D(
            ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0))
        )

        self.assertEqual(calculate_energy_3d("HHHH", square_chain), -1.0)

    def test_each_3d_optimizer_returns_a_valid_cubic_lattice_chain(self):
        for algorithm in ("sa", "ga", "hybrid"):
            with self.subTest(algorithm=algorithm):
                result = run_3d_algorithm(
                    algorithm,
                    "HPPHHPPP",
                    max_evaluations=25,
                    seed=42,
                )

                self.assertEqual(result.status, "completed")
                self.assertLessEqual(result.energy_evaluations, 25)
                self.assertTrue(
                    validate_structure_3d(result.structure, expected_length=8)
                )
                self.assertTrue(
                    all(len(coordinate) == 3 for coordinate in result.structure.coordinates)
                )
                self.assertTrue(any(z != 0 for _, _, z in result.structure.coordinates))
                self.assertEqual(
                    result.best_energy,
                    calculate_energy_3d("HPPHHPPP", result.structure),
                )
                self.assertEqual(
                    result.generated_candidates,
                    result.valid_candidates + result.invalid_candidates,
                )
                self.assertGreaterEqual(
                    result.generated_candidates, result.energy_evaluations
                )

    def test_invalid_3d_inputs_are_rejected(self):
        with self.assertRaises(ValueError):
            calculate_energy_3d(
                "HX",
                ProteinStructure3D(((0, 0, 0), (1, 0, 0))),
            )
        with self.assertRaises(ValueError):
            run_3d_algorithm("ga", "HPP", max_evaluations=0)


if __name__ == "__main__":
    unittest.main()

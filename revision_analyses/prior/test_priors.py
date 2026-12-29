import unittest
import warnings
from unittest.mock import Mock

import numpy as np

from revision_analyses.prior.priors import fit_recommended, human_functions


class RecommendedPriorTests(unittest.TestCase):
    def test_constant_human_strength_is_zero_in_recommended_fit(self):
        for expression in (0.0, 0.5, 2.0):
            with self.subTest(expression=expression):
                section = {
                    "gene_names": ["BDNF", "NTRK2", "Other"],
                    "expr": np.array([[expression, expression, 1.], [expression, expression, 2.]]),
                    "coords": np.array([[0., 0.], [1., 0.]]),
                }
                wrapper = Mock()
                with self.assertWarnsRegex(UserWarning, "LR score is constant"):
                    fit_recommended(wrapper, section, section, "human")
                strength = wrapper.solver.call_args.args[2]
                np.testing.assert_array_equal(strength, np.zeros((2, 2)))

    def test_human_strength_with_positive_range_keeps_minmax_scaling(self):
        score, _ = human_functions()
        a = {"n_spots": 2, "gene_names": ["Bdnf"], "expr": np.array([[1.], [2.]])}
        b = {"n_spots": 3, "gene_names": ["Ntrk2"], "expr": np.array([[2.], [3.], [4.]])}
        strength, top = score(a, b, {("BDNF", "NTRK2"): 0.5})
        np.testing.assert_array_equal(strength, np.array([[0., 1., 2.], [2., 4., 6.]]) / 6.)
        self.assertEqual(top, [("BDNF", "NTRK2", 0.5)])

    def test_nonfinite_human_strength_is_rejected(self):
        score, _ = human_functions()
        a = {"n_spots": 1, "gene_names": ["BDNF"], "expr": np.array([[np.inf]])}
        b = {"n_spots": 1, "gene_names": ["NTRK2"], "expr": np.ones((1, 1))}
        with self.assertRaisesRegex(ValueError, "Nonfinite LR strengths"):
            score(a, b, {("BDNF", "NTRK2"): 0.5})

    def test_all_lr_genes_are_rejected_before_fitting(self):
        for species, genes in (("human", ["BDNF", "NTRK2"]), ("mouse", ["Bdnf", "Ntrk2"])):
            with self.subTest(species=species):
                section = {
                    "gene_names": genes,
                    "expr": np.array([[2., 1.], [1., 2.]]),
                    "coords": np.array([[0., 0.], [1., 0.]]),
                }
                wrapper = Mock()
                wrapper.core.compute_lr_strength_matrix.return_value = (np.zeros((2, 2)), {})
                with self.assertRaisesRegex(ValueError, "at least one non-LR gene"):
                    fit_recommended(wrapper, section, section, species)
                wrapper.solver.assert_not_called()

    def test_outer_product_uses_promoted_counts_without_mutating_the_inputs(self):
        expected = np.array([[0., 1.], [1., 3.]]) / 3.
        for dtype, working in ((np.int16, np.float64), (np.uint16, np.float64),
                               (np.float16, np.float32), (np.float32, np.float32),
                               (np.float64, np.float64)):
            with self.subTest(dtype=dtype):
                expr = np.array([[200, 200, 1], [400, 400, 2]], dtype=dtype)
                section = dict(gene_names=["BDNF", "NTRK2", "Other"], expr=expr,
                               coords=np.eye(2))
                wrapper = Mock()
                fit_recommended(wrapper, section, section, "human")
                left, right, strength = wrapper.solver.call_args.args
                np.testing.assert_allclose(strength, expected, rtol=1e-6)
                self.assertEqual(left["expr"].dtype, working)
                self.assertEqual(right["expr"].dtype, working)
                self.assertIs(section["expr"], expr)
                self.assertEqual(expr.dtype, dtype)
                np.testing.assert_array_equal(expr, [[200, 200, 1], [400, 400, 2]])

    def test_missing_pairs_warn_only_when_guidance_is_requested(self):
        for species, ligand, count in (("human", "BDNF", 67), ("mouse", "Bdnf", 60)):
            with self.subTest(species=species):
                section = dict(gene_names=[ligand, "Other"], expr=np.eye(2), coords=np.eye(2))
                wrapper = Mock()
                wrapper.core.compute_lr_strength_matrix.return_value = (np.zeros((2, 2)), [])
                with self.assertWarnsRegex(UserWarning, f"Matched 0 of {count} recommended {species}"):
                    fit_recommended(wrapper, section, section, species)
                np.testing.assert_array_equal(wrapper.solver.call_args.args[2], np.zeros((2, 2)))
                with warnings.catch_warnings():
                    warnings.simplefilter("error", UserWarning)
                    fit_recommended(wrapper, section, section, species, gamma=0.)

    def test_invalid_arrays_are_rejected_before_scoring(self):
        for key, value in (("expr", np.full((2, 2), np.nan)),
                           ("coords", np.full((2, 2), np.inf)),
                           ("expr", np.eye(2, dtype=complex))):
            with self.subTest(key=key, dtype=value.dtype):
                section = dict(gene_names=["Bdnf", "Other"], expr=np.eye(2), coords=np.eye(2))
                wrapper = Mock()
                with self.assertRaises(ValueError):
                    fit_recommended(wrapper, section, {**section, key: value}, "mouse")
                wrapper.core.compute_lr_strength_matrix.assert_not_called()
                wrapper.solver.assert_not_called()

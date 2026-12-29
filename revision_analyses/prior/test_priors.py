import unittest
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

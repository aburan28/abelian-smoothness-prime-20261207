import unittest

from torus_endomorphism_scan import run_system


class TorusEndomorphismCompatibilityTest(unittest.TestCase):
    def test_original_exhaustive_systems(self):
        expected = [(0, 3660), (0, 4422), (0, 4422), (28, 10506)]
        for system, (hits, curves) in zip(
            ((61, 31, 2, 5), (67, 17, 4, 4), (67, 17, 2, 8), (103, 13, 8, 4)),
            expected,
        ):
            with self.subTest(system=system):
                summary, reports = run_system(*system, report_hits=False)
                self.assertEqual(summary["hits"], hits)
                self.assertEqual(summary["curves"], curves)
                self.assertEqual(summary["hits"], len(reports))
                for _, _, _, report in reports:
                    self.assertLessEqual(report["factor_base_size"], 3)
                    self.assertEqual(report["actual_bad"], 0)
                    self.assertEqual(report["transformed_bad"], 0)
                    self.assertGreater(report["fixed_bad"], 0)

    def test_all_hit_fields_and_relation_totals(self):
        totals = {
            "hits": 0,
            "actual": 0,
            "actual_bad": 0,
            "fixed_total": 0,
            "fixed_bad": 0,
            "transformed_total": 0,
            "transformed_bad": 0,
        }
        for system in ((103, 13, 8, 4), (181, 13, 8, 4), (271, 17, 4, 4)):
            summary, reports = run_system(*system, report_hits=False)
            for _, _, _, report in reports:
                self.assertEqual(report["kind"], "scalar")
                self.assertLessEqual(report["factor_base_size"], 3)
                for key in totals:
                    if key == "hits":
                        continue
                    totals[key] += report[key]
            totals["hits"] += summary["hits"]
        self.assertEqual(
            totals,
            {
                "hits": 136,
                "actual": 6832,
                "actual_bad": 0,
                "fixed_total": 12520,
                "fixed_bad": 10900,
                "transformed_total": 12520,
                "transformed_bad": 0,
            },
        )

    def test_larger_torus_has_no_compatible_endomorphism(self):
        summary, reports = run_system(193, 97, 2, 48, report_hits=False)
        self.assertEqual(summary["curves"], 37056)
        self.assertEqual(summary["hits"], 0)
        self.assertEqual(reports, [])


if __name__ == "__main__":
    unittest.main()

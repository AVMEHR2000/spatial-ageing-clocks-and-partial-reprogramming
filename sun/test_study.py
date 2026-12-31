"""Fast checks of the deposited audit, including cases where agreement is incomplete."""

from collections import Counter
import csv
import json
from pathlib import Path
import unittest

here = Path(__file__).resolve().parent
directory = here / "extended/results"
cohorts = ("aging_coronal", "aging_sagittal", "exercise", "reprogramming")


def data(name):
    with (directory / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class Study(unittest.TestCase):
    def test_hashes(self):
        for file, n in [
            ("external_inputs", 36),
            ("notebooks", 5),
            ("pdfs", 2),
            ("extended/inputs", 8),
        ]:
            manifest = json.loads((here / (file + ".json")).read_text())
            self.assertEqual(len(manifest), n)
            for name, info in manifest.items():
                self.assertEqual(Path(name).name, name)
                self.assertTrue(info["url"].startswith("https://"))
                self.assertGreater(info["bytes"], 0)
                self.assertRegex(info["sha256"], r"^[a-f0-9]{64}$")

    def test_samples(self):
        rows = [v for key in cohorts for v in data(key + "_metadata")]
        self.assertEqual(len(rows), 50)
        self.assertEqual(sum(int(v["cells"]) for v in rows), 4230943)
        for v in rows:
            self.assertEqual(v["cells"], v["table3_final"])
            self.assertEqual(v["cells"], v["table4_cells"])
            self.assertEqual(v["genes_in_table1"], "300")
            self.assertTrue(
                all(v[k] == "True" for k in ("age_match", "slide_match", "cohort_match"))
            )
        self.assertEqual(sum(v["monotone"] == "True" for v in data("filter_steps")), 50)
        self.assertEqual(sum(abs(float(v["difference"])) > 0.01 for v in data("filtered_qc")), 12)

    def test_composition(self):
        rows = data("aging_coronal_composition") + data("aging_sagittal_composition")
        self.assertEqual(len(rows), 107)
        for v in rows:
            self.assertLess(float(v["max_abs_error"]), 1e-10)
        self.assertEqual(
            sum(v["agreement"] == "True" for v in data("intervention_composition")), 66
        )

    def test_gene_trends(self):
        estimates = data("gene_age")
        self.assertEqual(len(estimates), 3960)
        self.assertLess(max(float(v["max_error"]) for v in estimates), 1e-10)
        labels = data("trajectories")
        self.assertEqual(len(labels), 23760)
        self.assertEqual(sum(v["assigned"] != v["published"] for v in labels), 107)
        self.assertEqual(
            [int(v["agreements"]) for v in data("trajectory_sensitivity")], [23653, 23646]
        )

    def test_ontology(self):
        rows = data("go_filter")
        self.assertEqual(len(rows), 77)
        self.assertEqual(sum(int(v["numeric_rows"]) for v in rows), 7807)
        self.assertEqual(sum(int(v["published_rows"]) for v in rows), 7772)
        for v in rows:
            self.assertEqual(v["identical_term_set"], "TRUE")
            self.assertEqual(v["published_rows"], v["printed_values_matching"])
            self.assertEqual(v["formatted_rows"], v["published_rows"])
        self.assertEqual(sum(int(v["all_fields_match"]) for v in data("go_reconstruction")), 7772)
        diff = data("go_filter_differences")
        self.assertEqual(len(diff), 35)
        self.assertTrue(all("e-" in v["rendered"] and float(v["p"]) < 0.0001 for v in diff))

    def test_visual_checks(self):
        self.assertEqual(sum(int(v["matched"]) for v in data("go_image_checks")), 1398)
        self.assertTrue(all(v["matched"] == v["total"] for v in data("go_image_checks")))
        colors = data("ed5a_colour_check")
        self.assertEqual(len(colors), 112)
        self.assertLess(max(float(v["abs_difference"]) for v in colors), 0.004)

    def test_point_estimates(self):
        s = data("s12")
        self.assertEqual(
            Counter((v["sheet"], v["match_3sf"]) for v in s),
            {
                ("main", "True"): 88,
                ("main", ""): 42,
                ("mean", "True"): 56,
                ("filtered", "True"): 56,
            },
        )
        for v in s:
            if "140 genes" in v["dataset"]:
                self.assertFalse(v["months"])
                self.assertFalse(v["rerun_table"])
                self.assertEqual(v["archived_point_match"], "True")
            else:
                self.assertEqual(float(format(float(v["months"]), ".3g")), float(v["published"]))
        for key in ("point", "low", "high"):
            self.assertEqual(sum(v["archived_" + key + "_match"] == "True" for v in s), 212)
        self.assertEqual(sum(v["match_3sf"] == "True" for v in data("sagittal_checks")), 22)

    def test_external_data(self):
        self.assertEqual(len({v["sample"] for v in data("ximerakis_samples")}), 16)
        self.assertEqual(sum(v["match_3sf"] == "True" for v in data("ximerakis")), 16)
        self.assertEqual(
            Counter((v["matrix"], v["match_3sf"]) for v in data("zeng")),
            {("raw", "True"): 12, ("normalized", "False"): 12},
        )
        archive = data("pilot_archive")
        self.assertEqual({v["age"] for v in archive}, {"3"})
        self.assertEqual(
            sum(int(v["cells"]) for v in archive if v["folder"] == "SVZFullFinal"), 10364
        )
        self.assertEqual(
            sum(int(v["cells"]) for v in data("injury_inputs") if v["same_ids"] == "True"), 347968
        )

    def test_lps(self):
        labels = {
            ("OPC", "CC/ACO"): (916, 621),
            ("OPC", "CTX"): (2071, 1391),
            ("OPC", "STR"): (432, 388),
            ("OPC", "VEN"): (35, 27),
            ("Oligodendrocyte", "CC/ACO"): (23858, 12591),
            ("Oligodendrocyte", "CTX"): (13222, 7548),
            ("Oligodendrocyte", "STR"): (4690, 4050),
            ("Oligodendrocyte", "VEN"): (241, 110),
        }
        for v in data("allen_expression"):
            if v["genes"] == "Ifng":
                continue
            key = v["cell_type"], v["region"]
            self.assertEqual(labels.pop(key), (int(v["control_cells"]), int(v["lps_cells"])))
            if key == ("OPC", "VEN"):
                self.assertEqual(round(float(v["p"]), 4), 0.0087)
            else:
                self.assertLess(float(v["p"]), 1e-20)
        self.assertFalse(labels)

    def test_proximity(self):
        rows = data("s15")
        self.assertEqual(len(rows), 15)
        self.assertEqual(sum(not v["calculated"] for v in rows), 2)
        for v in rows:
            if not v["calculated"]:
                self.assertIn("Androvic", v["source"])
                continue
            delta = abs(float(v["calculated"]) - float(v["published"]))
            self.assertAlmostEqual(delta, float(v["absolute_error"]))
            self.assertLess(
                delta,
                1e-4 if "Kukanja" in v["source"] else 2e-5 if "Allen" in v["source"] else 1e-8,
            )
        for key in cohorts:
            for v in data(key + "_distances"):
                self.assertEqual(abs(float(v["error"])) < 1e-8, key == "aging_coronal")
        for v in data("kukanja_regions"):
            self.assertAlmostEqual(float(v["radius"]), float(v["notebook_radius"]), places=8)

    def test_glial_controls(self):
        micro, oligo = data("activation")
        self.assertEqual(
            [(int(v["near"]), int(v["far"])) for v in (micro, oligo)], [(16, 15), (64, 64)]
        )
        self.assertEqual([round(float(v["p"]), 2) for v in (micro, oligo)], [0.95, 0.39])
        self.assertEqual(len(data("activation_histograms")), 160)

    def test_marker_counts(self):
        rows = data("t_cell_markers")
        self.assertEqual([int(v["positive"]) for v in rows], [941, 510, 226, 13])
        for v in rows:
            self.assertEqual(int(v["total"]), 1042)
            self.assertAlmostEqual(float(v["fraction"]), int(v["positive"]) / 1042)

    def test_graph_refits(self):
        rows = data("graph_comparison")
        self.assertEqual(len(rows), 12)
        for suffix, kind, n in [("", "pruned", 27840), ("_stored", "stored", 28299)]:
            self.assertEqual(len(data("graph_refit" + suffix)), 49)
            self.assertEqual(
                sum(
                    int(v["graphs"])
                    for v in data("graph_counts" + suffix)
                    if v["included_in_5F"] == "True"
                ),
                n,
            )
            for ct in ("NSC", "T cell", "Endothelial"):
                group = [v for v in rows if v["edges"] == kind and v["celltype"] == ct]
                self.assertEqual(sum(int(v["n"]) for v in group), n)
                for v in group:
                    self.assertEqual(int(v["n"]) - int(v["published_n"]), int(v["difference"]))
                    if ct != "Endothelial":
                        self.assertEqual(
                            float(v["median"]) > 0, (ct == "T cell") == (v["mode"] == "add")
                        )

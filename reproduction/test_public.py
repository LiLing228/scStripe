"""Small offline checks for public inputs and the 6f to 6g handoff."""
import gzip
import io
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

import build_public
import download_data
from panels.fig6g import eligible_celltypes


class PublicInputs(unittest.TestCase):
    def setUp(self):
        self.table = pd.DataFrame({
            "Cellname": ["first", "second"],
            "Celltype": ["epiblast and PS", "early neurons"],
            "Stage": ["E70", "E85"],
            "Cellcycle phase": ["G1", "G2"],
        })

    def test_geo_and_prepared_metadata(self):
        md = download_data.normalize_metadata(self.table)
        self.assertEqual(md["Cell type"].tolist(), self.table["Celltype"].tolist())
        pd.testing.assert_frame_equal(download_data.normalize_metadata(md), md)
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            download_data.normalize_metadata(md.assign(Celltype="blood"))
        with self.assertRaisesRegex(ValueError, "barcodes"):
            download_data.normalize_metadata(md.assign(Cellname="same"))

    def test_barcode_alignment(self):
        md = download_data.normalize_metadata(self.table)
        with patch.object(pd, "read_csv", return_value=md):
            for barcode in ("first", "unknown"):
                rna = io.StringIO(f"gene\tsecond\t{barcode}\nOtx2\t1\t0\n")
                with patch.object(gzip, "open", return_value=rna):
                    if barcode == "first":
                        download_data.validate_hires(Path("hires"), "early_neurons")
                    else:
                        with self.assertRaisesRegex(ValueError, "barcodes differ"):
                            download_data.validate_hires(Path("hires"), "early_neurons")

    def test_wrong_release(self):
        for release in ["M19", "M20"]:
            gtf = io.StringIO(f"##description: GRCm38 version {release}\nchr1\ttest\tgene\t1\t2\n")
            with patch.object(gzip, "open", return_value=gtf):
                if release == "M19":
                    build_public.check_m19("fixture")
                else:
                    with self.assertRaisesRegex(ValueError, "M19"):
                        build_public.check_m19("fixture")

    def test_download_retry(self):
        with patch.object(Path, "is_file", return_value=False), \
                patch.object(download_data, "_transfer", side_effect=[TimeoutError(), None]) as transfer, \
                patch.object(download_data.time, "sleep"):
            download_data.download("https://example.org/file", Path("fixture"))
            self.assertEqual(transfer.call_count, 2)

    def test_before_archive(self):
        calls = []
        cfg = {"6e": {"celltype": "early_neurons"}}
        with patch.object(build_public, "download", side_effect=lambda url, path: calls.append(path.name)), \
                patch.object(build_public, "prepare_hires"), \
                patch.object(build_public, "validate_hires", side_effect=ValueError("bad metadata")), \
                patch.object(build_public, "fetch_m19") as m19, patch.object(build_public, "run"):
            build_public.fetch(Path("."), "figure4", 1, "python", cfg, None)
            m19.assert_not_called()
            with self.assertRaisesRegex(ValueError, "bad metadata"):
                build_public.fetch(Path("."), "hires", 1, "python", cfg, None)
        self.assertNotIn("GSE223917_RAW.tar", calls)

    def test_all_positive_top25_types(self):
        summary = pd.DataFrame({"celltype": ["epiblast_and_PS", "blood", "early_neurons"],
                                "n_top25_one_side_50000": [10, 0, 3]})
        with patch.object(pd, "read_csv", return_value=summary):
            self.assertEqual(eligible_celltypes(Path(".")), ["epiblast_and_PS", "early_neurons"])
            summary.loc[0, "n_top25_one_side_50000"] = 0
            self.assertEqual(eligible_celltypes(Path(".")), ["early_neurons"])


if __name__ == "__main__":
    unittest.main()

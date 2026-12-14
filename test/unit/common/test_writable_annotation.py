import json
import shutil
import tempfile
import unittest
from os import path, listdir
from unittest.mock import Mock

import numpy as np
import pandas as pd

import test.decode_fbs as decode_fbs
from server.common.annotations.local_file_csv import AnnotationsLocalFile
from server.common.rest import annotations_put_fbs_helper, schema_get_helper
from server.data_common.matrix_loader import MatrixDataType
from test.unit import data_with_tmp_annotations, make_fbs


class WritableAnnotationTest(unittest.TestCase):
    def setUp(self):
        self.data, self.tmp_dir, self.annotations = data_with_tmp_annotations(MatrixDataType.H5AD)
        self.data.dataset_config.user_annotations = self.annotations

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)

    def annotation_put_fbs(self, fbs):
        annotations_put_fbs_helper(self.data, fbs)
        res = json.dumps({"status": "OK"})
        return res

    def test_error_checks(self):
        # verify that the expected errors are generated
        n_rows = self.data.get_shape()[0]
        fbs_bad = make_fbs({"louvain": pd.Series(["undefined"] * n_rows, dtype="category")})

        # ensure we catch attempt to overwrite non-writable data
        with self.assertRaises(KeyError):
            self.annotation_put_fbs(fbs_bad)

    def test_write_to_file(self):
        # verify the file is written as expected
        n_rows = self.data.get_shape()[0]
        fbs = make_fbs(
            {
                "cat_A": pd.Series(["label_A"] * n_rows, dtype="category"),
                "cat_B": pd.Series(["label_B"] * n_rows, dtype="category"),
            }
        )
        res = self.annotation_put_fbs(fbs)
        self.assertEqual(res, json.dumps({"status": "OK"}))
        self.assertTrue(path.exists(self.annotations.label_output_file))
        df = pd.read_csv(self.annotations.label_output_file, index_col=0, header=0, comment="#")
        self.assertEqual(df.shape, (n_rows, 2))
        self.assertEqual(set(df.columns), {"cat_A", "cat_B"})
        self.assertTrue(self.data.original_obs_index.equals(df.index))
        self.assertTrue(np.all(df["cat_A"] == ["label_A"] * n_rows))
        self.assertTrue(np.all(df["cat_B"] == ["label_B"] * n_rows))

        # verify complete overwrite on second attempt, AND rotation occurs
        fbs = make_fbs(
            {
                "cat_A": pd.Series(["label_A1"] * n_rows, dtype="category"),
                "cat_C": pd.Series(["label_C"] * n_rows, dtype="category"),
            }
        )
        res = self.annotation_put_fbs(fbs)
        self.assertEqual(res, json.dumps({"status": "OK"}))
        self.assertTrue(path.exists(self.annotations.label_output_file))
        df = pd.read_csv(self.annotations.label_output_file, index_col=0, header=0, comment="#")
        self.assertEqual(set(df.columns), {"cat_A", "cat_C"})
        self.assertTrue(np.all(df["cat_A"] == ["label_A1"] * n_rows))
        self.assertTrue(np.all(df["cat_C"] == ["label_C"] * n_rows))

        # rotation
        name, ext = path.splitext(self.annotations.label_output_file)
        backup_dir = f"{name}-backups"
        self.assertTrue(path.isdir(backup_dir))
        found_files = listdir(backup_dir)
        self.assertEqual(len(found_files), 1)

    def test_file_rotation_to_max_9(self):
        # verify we stop rotation at 9
        n_rows = self.data.get_shape()[0]
        fbs = make_fbs(
            {
                "cat_A": pd.Series(["label_A"] * n_rows, dtype="category"),
                "cat_B": pd.Series(["label_B"] * n_rows, dtype="category"),
            }
        )
        for i in range(0, 11):
            res = self.annotation_put_fbs(fbs)
            self.assertEqual(res, json.dumps({"status": "OK"}))

        name, ext = path.splitext(self.annotations.label_output_file)
        backup_dir = f"{name}-backups"
        self.assertTrue(path.isdir(backup_dir))
        found_files = listdir(backup_dir)
        self.assertTrue(len(found_files) <= 9)

    def test_put_get_roundtrip(self):
        # verify that OBS PUTs (annotation_put_fbs) are accessible via
        # GET (annotation_to_fbs_matrix)

        n_rows = self.data.get_shape()[0]
        fbs = make_fbs(
            {
                "cat_A": pd.Series(["label_A"] * n_rows, dtype="category"),
                "cat_B": pd.Series(["label_B"] * n_rows, dtype="category"),
            }
        )

        # put
        res = self.annotation_put_fbs(fbs)
        self.assertEqual(res, json.dumps({"status": "OK"}))

        # get
        labels = self.annotations.read_labels(None)
        fbsAll = self.data.annotation_to_fbs_matrix("obs", None, labels)
        schema = schema_get_helper(self.data)
        annotations = decode_fbs.decode_matrix_FBS(fbsAll)
        obs_index_col_name = schema["annotations"]["obs"]["index"]
        self.assertEqual(annotations["n_rows"], n_rows)
        self.assertEqual(annotations["n_cols"], 7)
        self.assertIsNone(annotations["row_idx"])
        self.assertEqual(
            annotations["col_idx"],
            [obs_index_col_name, "n_genes", "percent_mito", "n_counts", "louvain", "cat_A", "cat_B"],
        )
        col_idx = annotations["col_idx"]
        self.assertEqual(annotations["columns"][col_idx.index("cat_A")], ["label_A"] * n_rows)
        self.assertEqual(annotations["columns"][col_idx.index("cat_B")], ["label_B"] * n_rows)

        # verify the schema was updated
        all_col_schema = {c["name"]: c for c in schema["annotations"]["obs"]["columns"]}
        self.assertEqual(
            all_col_schema["cat_A"],
            {"name": "cat_A", "type": "categorical", "categories": ["label_A"], "writable": True},
        )
        self.assertEqual(
            all_col_schema["cat_B"],
            {"name": "cat_B", "type": "categorical", "categories": ["label_B"], "writable": True},
        )

    def test_put_float_data(self):
        # verify that OBS PUTs (annotation_put_fbs) are accessible via
        # GET (annotation_to_fbs_matrix)

        n_rows = self.data.get_shape()[0]

        # verifies that floating point with decimals fail.
        fbs = make_fbs({"cat_F_FAIL": pd.Series([1.1] * n_rows, dtype=np.dtype("float"))})
        with self.assertRaises(ValueError) as exception_context:
            res = self.annotation_put_fbs(fbs)
        self.assertEqual(str(exception_context.exception), "Columns may not have floating point types")

        # verifies that floating point that can be converted to int passes
        fbs = make_fbs({"cat_F_PASS": pd.Series([1.0] * n_rows, dtype="float")})
        res = self.annotation_put_fbs(fbs)
        self.assertEqual(res, json.dumps({"status": "OK"}))

        # check read_labels
        labels = self.annotations.read_labels(None)
        fbsAll = self.data.annotation_to_fbs_matrix("obs", None, labels)
        schema = schema_get_helper(self.data)
        annotations = decode_fbs.decode_matrix_FBS(fbsAll)
        self.assertEqual(annotations["n_rows"], n_rows)
        all_col_schema = {c["name"]: c for c in schema["annotations"]["obs"]["columns"]}
        self.assertEqual(
            all_col_schema["cat_F_PASS"],
            {"name": "cat_F_PASS", "type": "int32", "writable": True},
        )


class LabelsCsvReloadTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = path.join(directory.name, "labels.csv")

    def _annotations(self):
        return AnnotationsLocalFile({"user-annotations": True}, None, self.path, None)

    def _mock_adaptor(self, location="sample.h5ad"):
        adaptor = Mock()
        adaptor.get_last_mod_time.return_value = None
        adaptor.get_location.return_value = location
        return adaptor

    def test_cold_reload_preserves_hash_in_ids_columns_and_labels(self):
        for location, index_name in (
            ("sample.h5ad", "index"),
            ("sample.h5ad", "# cell id"),
            ('a,"b.h5ad', "index"),
        ):
            with self.subTest(location=location, index_name=index_name):
                adaptor = self._mock_adaptor(location=location)
                expected = pd.DataFrame(
                    {
                        "quoted_first": pd.Categorical(
                            ["a,b", 'x"y#z', "line1\n#line2", '"#"'],
                        ),
                        "group#2": pd.Categorical(
                            ["T cell #1", "#", "T cell\r#1", "plain"],
                        ),
                        "#col": pd.Categorical(["A", "B#2", "C", "#D"]),
                    },
                    index=pd.CategoricalIndex(
                        ["plain", "#first", "cell#2", "Sample#BARCODE-1"],
                        name=index_name,
                    ),
                )
                self._annotations().write_labels(expected, adaptor)

                reloaded = self._annotations().read_labels(adaptor)
                self.assertEqual(len(reloaded), len(expected))
                pd.testing.assert_frame_equal(
                    reloaded,
                    expected,
                    check_categorical=False,
                )

                # Published annotation guide recipe should also round-trip "#".
                user_df = pd.read_csv(
                    self.path,
                    index_col=0,
                    header=0,
                    dtype="category",
                    comment="#",
                )
                self.assertEqual(list(user_df.index), list(expected.index))
                self.assertEqual(user_df.index.name, expected.index.name)
                self.assertEqual(list(user_df.columns), list(expected.columns))
                for col in expected.columns:
                    self.assertEqual(list(user_df[col]), list(expected[col]))

                # A subsequent save after cold reload must remain lossless.
                self._annotations().write_labels(reloaded, adaptor)
                reloaded_again = self._annotations().read_labels(adaptor)
                pd.testing.assert_frame_equal(
                    reloaded_again,
                    expected,
                    check_categorical=False,
                )

    def test_float32_obs_names_and_comment_lines_preserved(self):
        adaptor = self._mock_adaptor()
        df = pd.DataFrame(
            {
                "group#2": pd.Categorical(["T cell #1", "#label"]),
                "count": np.array([1, 2], dtype=np.int32),
            },
            index=pd.Index(np.array([0.1, 1.2], dtype=np.float32), name="f32_obs"),
        )
        self._annotations().write_labels(df, adaptor)

        # Insert an extra "#" comment line between the generated header and CSV header.
        with open(self.path, encoding="utf-8", newline="") as f:
            lines = f.readlines()
        lines.insert(2, "# user note\n")
        with open(self.path, "w", encoding="utf-8", newline="") as f:
            f.writelines(lines)

        reloaded = self._annotations().read_labels(adaptor)
        self.assertEqual(list(reloaded.index), ["0.1", "1.2"])
        self.assertEqual(list(reloaded["group#2"]), ["T cell #1", "#label"])
        self.assertEqual(list(reloaded["count"]), ["1", "2"])

        # Joining the published recipe back to string adata.obs.index must match.
        adata_obs = pd.DataFrame(index=pd.Index(["0.1", "1.2"], name="f32_obs"))
        user_df = pd.read_csv(
            self.path,
            index_col=0,
            header=0,
            dtype="category",
            comment="#",
        )
        joined = adata_obs.join(user_df)
        self.assertEqual(list(joined["group#2"]), ["T cell #1", "#label"])

        # Default pandas read_csv (without dtype="category") still infers integer dtype.
        inferred_df = pd.read_csv(self.path, index_col=0, header=0, comment="#")
        self.assertTrue(np.issubdtype(inferred_df["count"].dtype, np.integer))

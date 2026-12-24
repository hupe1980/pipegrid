"""Offline regression tests for the steady-state comparison."""

import io
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from oracle import destest


class ReferenceTests(unittest.TestCase):
    def test_offline(self):
        output = io.StringIO()
        with (
            patch("urllib.request.urlopen", side_effect=AssertionError),
            redirect_stdout(output),
        ):
            destest.report(offline=True)
        self.assertIn("50 junctions", output.getvalue())

    def test_unreported_leaf(self):
        expected = destest.temperatures()
        self.assertEqual(len(expected), 50)
        for delta in (1e-4, float("nan")):
            actual = expected.copy()
            actual["return", "16"] += delta
            with self.assertRaisesRegex(ValueError, "return 16"):
                destest.check_temperatures(actual)

    def test_oversized(self):
        with (
            patch("urllib.request.urlopen") as request,
            self.assertRaisesRegex(ValueError, "65536"),
        ):
            read = request.return_value.__enter__.return_value.read
            read.return_value = b"x" * 65537
            destest.reference(next(iter(destest.MODELS)))
        read.assert_called_once_with(65537)

    def test_changed_submission(self):
        model = next(iter(destest.MODELS))
        with (
            patch("urllib.request.urlopen", return_value=io.BytesIO(b"changed")),
            patch("csv.reader", side_effect=AssertionError),
            self.assertRaisesRegex(ValueError, f"SHA-256.*{model}"),
        ):
            destest.reference(model)

    def test_no_partial_output(self):
        output = io.StringIO()
        with (
            patch.object(destest, "reference", side_effect=[[0] * 17, OSError()]),
            redirect_stdout(output),
            self.assertRaises(OSError),
        ):
            destest.report(offline=False)
        self.assertEqual(output.getvalue(), "")

    def test_dynamic_needs_the_pinned_files(self):
        with (
            patch("urllib.request.urlopen", return_value=io.BytesIO(b"changed")),
            self.assertRaisesRegex(ValueError, "SHA-256.*heat_profile"),
        ):
            destest.dynamic()

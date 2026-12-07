#!/usr/bin/env python3

from os import linesep
from io import StringIO
from itertools import product
from contextlib import redirect_stdout
from unittest import TestCase, main
from unittest.mock import mock_open, patch
from pandas import DataFrame as PandasDataFrame
from polars import DataFrame as PolarsDataFrame
from mcnp_utilities.lib.tables import PrintedTable, write_latex_table


RENDERERS = (
  "to_latex_table",
  "to_latex_subtable",
  "to_latex_longtable",
)

class TestPrintedTable(TestCase):
  def test_different_init_table(self):
    my_pt = PrintedTable(df=PandasDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_pandas_init = my_pt.to_latex_table()

    my_pt = PrintedTable(df=PolarsDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_polars_init = my_pt.to_latex_table()

    self.assertMultiLineEqual(df_pandas_init, df_polars_init)

  def test_different_init_subtable(self):
    my_pt = PrintedTable(df=PandasDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_pandas_init = my_pt.to_latex_subtable(r'\linewidth')

    my_pt = PrintedTable(df=PolarsDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_polars_init = my_pt.to_latex_subtable(r'\linewidth')

    self.assertMultiLineEqual(df_pandas_init, df_polars_init)

  def test_different_init_longtable(self):
    my_pt = PrintedTable(df=PandasDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_pandas_init = my_pt.to_latex_longtable()

    my_pt = PrintedTable(df=PolarsDataFrame({'h1' : ['a', 'b', 'c'], 'h2' : [1, 2, 3]}))
    df_polars_init = my_pt.to_latex_longtable()

    self.assertMultiLineEqual(df_pandas_init, df_polars_init)

  def make_table(self):
    return PrintedTable({"A": [1, 2], "B": [3, 4]})

  def test_exact_default_latex_output(self):
    cases = {
      "to_latex_table": [
        r"\begin{table}[!htbp]",
        r"  \centering",
        r"  \begin{tabular}{c|c}",
        r"    A & B \\",
        r"    1 & 3 \\",
        r"    2 & 4 \\",
        r"  \end{tabular}",
        r"\end{table}",
      ],
      "to_latex_subtable": [
        r"\begin{subtable}[*]{\textwidth}",
        r"  \centering",
        r"  \begin{tabular}{c|c}",
        r"    A & B \\",
        r"    1 & 3 \\",
        r"    2 & 4 \\",
        r"  \end{tabular}",
        r"\end{subtable}",
      ],
      "to_latex_longtable": [
        r"\begin{longtable}[c]{c|c}",
        r"  \centering",
        r"  A & B \\",
        r"  1 & 3 \\",
        r"  2 & 4 \\",
        r"\end{longtable}",
      ],
    }

    for method, expected_lines in cases.items():
      with self.subTest(method=method):
        result = getattr(self.make_table(), method)()
        self.assertEqual(result, linesep.join(expected_lines))

  def test_exact_text_output(self):
    expected = linesep.join([
      "┌───┬───┐",
      "│ A ┆ B │",
      "╞═══╪═══╡",
      "│ 1 ┆ 3 │",
      "│ 2 ┆ 4 │",
      "└───┴───┘",
    ])
    self.assertEqual(str(self.make_table()), expected)

  def test_column_alignment_and_borders(self):
    cases = (
      ("builtin", False, "l|c|r"),
      ("builtin", True, "|l|c|r|"),
      ("booktabs", False, "lcr"),
      ("booktabs", True, "|lcr|"),
    )

    for method, (table_type, outer_box, spec) in product(RENDERERS, cases):
      with self.subTest(method=method, table_type=table_type, outer_box=outer_box):
        table = PrintedTable(
          {"A": [1], "B": [2], "C": [3]},
          alignment=["<", "^", ">"],
        )
        result = getattr(table, method)(
          table_type=table_type,
          outer_box=outer_box,
        )
        opening = (
          rf"\begin{{longtable}}[c]{{{spec}}}"
          if method == "to_latex_longtable"
          else rf"\begin{{tabular}}{{{spec}}}"
        )
        self.assertIn(opening, result)

  def test_rule_combinations(self):
    for method, table_type, outer_box, hlines in product(
      RENDERERS, ("builtin", "booktabs"), (False, True), (False, True)
    ):
      with self.subTest(
        method=method,
        table_type=table_type,
        outer_box=outer_box,
        hlines=hlines,
      ):
        captured = StringIO()
        with redirect_stdout(captured):
          result = getattr(self.make_table(), method)(
            table_type=table_type,
            outer_box=outer_box,
            hlines=hlines,
          )

        if table_type == "booktabs":
          for rule in (r"\toprule", r"\midrule", r"\bottomrule"):
            self.assertEqual(result.count(rule), 1)
          self.assertNotIn(r"\hline", result)
          expected_warning = (
            'Warning: Argument "hlines" is ignored for booktabs tables!\n'
            if hlines else ""
          )
          self.assertEqual(captured.getvalue(), expected_warning)
        else:
          for rule in (r"\toprule", r"\midrule", r"\bottomrule"):
            self.assertNotIn(rule, result)
          # Outer borders + header and first body-row suffixes.
          expected_count = 2 * int(outer_box) + 2 * int(hlines)
          self.assertEqual(result.count(r"\hline"), expected_count)
          self.assertEqual(captured.getvalue(), "")

          rows = [
            line.strip()
            for line in result.splitlines()
            if " & " in line
          ]
          suffix = r" \hline" if hlines else ""
          self.assertEqual(rows, [
            r"A & B \\" + suffix,
            r"1 & 3 \\" + suffix,
            r"2 & 4 \\",
          ])

  def test_longtable_repeated_headers(self):
    result = self.make_table().to_latex_longtable(
      table_type="booktabs",
      copy_headers=True,
    )
    expected = linesep.join([
      r"\begin{longtable}[c]{cc}",
      r"  \centering",
      r"  \toprule",
      r"  A & B \\",
      r"  \midrule",
      r"  \endfirsthead",
      r"  \toprule",
      r"  A & B \\",
      r"  \midrule",
      r"  \endhead",
      r"  1 & 3 \\",
      r"  2 & 4 \\",
      r"  \bottomrule",
      r"\end{longtable}",
    ])
    self.assertEqual(result, expected)

  def test_outer_indentation(self):
    for method in RENDERERS:
      with self.subTest(method=method):
        render = getattr(self.make_table(), method)
        baseline = render(indentation_size=3)
        indented = render(
          indentation_level=2,
          indentation_size=3,
        )
        expected = linesep.join(" " * 6 + line for line in baseline.split(linesep))
        self.assertEqual(indented, expected)

  def test_formatting_and_state_reset(self):
    for method in RENDERERS:
      with self.subTest(method=method):
        table = PrintedTable({"A_B": ["x&y"]})
        original_headers = table.headers.copy()
        original_elements = [row.copy() for row in table.elements]
        original_widths = table.column_widths.copy()
        original_text = str(table)

        render = getattr(table, method)
        options = {
          "escape_special_chars": "all",
          "elements_in_math_mode": True,
          "bold_headers": True,
        }
        first = render(**options)

        self.assertIn(r"\textbf{A\_B}", first)
        self.assertIn(r"$x\&y$", first)
        self.assertEqual(table.headers, original_headers)
        self.assertEqual(table.elements, original_elements)
        self.assertEqual(table.column_widths, original_widths)
        self.assertEqual(str(table), original_text)

        # Rendering twice must not accumulate escaping or formatting.
        self.assertEqual(render(**options), first)

  def test_invalid_options(self):
    cases = (
      ({"table_type": "invalid"}, "Unrecognized table type"),
      (
        {"escape_special_chars": "invalid"},
        'Argument "escape_special_chars" must be one of',
      ),
    )
    for method, (options, message) in product(RENDERERS, cases):
      with self.subTest(method=method, options=options):
        with self.assertRaisesRegex(AssertionError, message):
          getattr(self.make_table(), method)(**options)

  def test_empty_and_single_row_tables(self):
    for method, values in product(RENDERERS, ([], [1])):
      with self.subTest(method=method, values=values):
        table = PrintedTable({"A": values})
        result = getattr(table, method)(hlines=True)
        rows = [
          line.strip()
          for line in result.splitlines()
          if r"\\" in line
        ]
        expected = [r"A \\ \hline"]
        if values:
          expected.append(r"1 \\")
        self.assertEqual(rows, expected)

  def test_formatters_and_default_alignment(self):
    formatter = lambda value: f"{value:.2f}"
    table = PrintedTable(
      {"A": [1.25], "B": [2]},
      column_formatter_dict={
        "A": formatter,
        "unused": str,
      },
    )
    self.assertEqual(table.elements, [["1.25", "2"]])
    self.assertEqual(table.alignment, ["^", "^"])
    self.assertEqual(set(table.column_formatter_dict), {"A", "B"})
    self.assertIs(table.column_formatter_dict["A"], formatter)
    self.assertIs(table.column_formatter_dict["B"], str)

  def test_mixed_numeric_columns_preserve_integer_formatting(self):
    for dataframe_type in (PandasDataFrame, PolarsDataFrame):
      with self.subTest(backend=dataframe_type.__module__):
        df = dataframe_type({
          "A": [1.25, 3.5],
          "B": [2, 4],
        })
        table = PrintedTable(
          df,
          column_formatter_dict={
            "A": lambda value: f"{value:.2f}",
          },
        )

        expected = [["1.25", "2"], ["3.50", "4"]]
        self.assertEqual(table.elements, expected)

        table.reset_table()
        self.assertEqual(table.elements, expected)

  def test_nonstring_headers_are_normalized(self):
    df = PandasDataFrame({0: [1.234], 1: [2]})
    original = df.copy(deep=True)

    table = PrintedTable(
      df,
      column_formatter_dict={
        "0": lambda value: f"{value:.2f}",
      },
    )

    self.assertEqual(table.headers, ["0", "1"])
    self.assertEqual(list(table.df.columns), ["0", "1"])
    self.assertEqual(table.elements, [["1.23", "2"]])

    # The caller's DataFrame must remain unchanged.
    self.assertTrue(df.equals(original))

    # Rendering and resetting must still work.
    table.to_latex_table()
    self.assertEqual(table.headers, ["0", "1"])
    self.assertEqual(table.elements, [["1.23", "2"]])

  def test_ambiguous_headers_are_rejected(self):
    for columns in (["A", "A"], [1, "1"]):
      with self.subTest(columns=columns):
        df = PandasDataFrame([[10, 20]], columns=columns)

        with self.assertRaisesRegex(ValueError, "unique after conversion to strings",):
          PrintedTable(df)

  def test_string_headers_work_for_both_backends(self):
    for dataframe_type in (PandasDataFrame, PolarsDataFrame):
      with self.subTest(backend=dataframe_type.__module__):
        df = dataframe_type({"A": [1.25], "B": [2]})
        table = PrintedTable(df)

        self.assertEqual(table.headers, ["A", "B"])
        self.assertEqual(table.elements, [["1.25", "2"]])
        self.assertIsNot(table.df, df)

  def test_transpose_for_both_backends(self):
    for dataframe_type in (PandasDataFrame, PolarsDataFrame):
      for first_header in (None, "Field"):
        with self.subTest(backend=dataframe_type.__module__, first_header=first_header):
          df = dataframe_type({
            "Name": ["x", "y"],
            "A": [1, 2],
            "B": [3, 4],
          })
          table = PrintedTable(
            df,
            alignment=["<", ">", ">"],
            column_formatter_dict={
              "A": lambda value: f"{value:.2f}",
            },
          )

          result = table.transpose(first_header)

          self.assertIsNone(result)
          self.assertIsInstance(table.df, dataframe_type)
          self.assertEqual(
            table.headers,
            [first_header or "Name", "x", "y"],
          )
          self.assertEqual(
            table.elements,
            [["A", "1", "2"], ["B", "3", "4"]],
          )
          self.assertEqual(table.alignment, ["^", "^", "^"])
          self.assertTrue(all(
            formatter is str
            for formatter in table.column_formatter_dict.values()
          ))

          # Rendering/resetting must preserve the transposed data.
          before = str(table)
          table.to_latex_table()
          self.assertEqual(str(table), before)

          # The caller's DataFrame remains unchanged.
          self.assertEqual(list(df.columns), ["Name", "A", "B"])
          self.assertEqual(df.shape, (2, 3))

  def test_transpose_preserves_mixed_scalar_formatting(self):
    for dataframe_type in (PandasDataFrame, PolarsDataFrame):
      with self.subTest(backend=dataframe_type.__module__):
        table = PrintedTable(dataframe_type({
          "Name": ["x"],
          "Integer": [2],
          "Float": [1.25],
          "Text": ["hello"],
        }))

        table.transpose()

        self.assertEqual(table.headers, ["Name", "x"])
        self.assertEqual(table.elements, [
          ["Integer", "2"],
          ["Float", "1.25"],
          ["Text", "hello"],
        ])

  def test_transpose_rejects_duplicate_headers(self):
    for dataframe_type in (PandasDataFrame, PolarsDataFrame):
      # Duplicate values, or a value matching the first header.
      for labels in (["x", "x"], ["Name", "y"]):
        with self.subTest(backend=dataframe_type.__module__, labels=labels):
          table = PrintedTable(dataframe_type({
            "Name": labels,
            "A": [1, 2],
          }))
          original_df = table.df
          original_text = str(table)

          with self.assertRaisesRegex(ValueError, "unique after conversion to strings"):
            table.transpose()

          self.assertIs(table.df, original_df)
          self.assertEqual(str(table), original_text)

class TestFileWriting(TestCase):
  def test_class_writers_match_renderers(self):
    for renderer in RENDERERS:
      with self.subTest(renderer=renderer):
        table = PrintedTable({"A": [1]})
        options = {"table_type": "booktabs", "outer_box": True}
        expected = getattr(table, renderer)(**options)
        writer = renderer.replace("to_", "write_", 1)

        mocked_open = mock_open()
        with patch("builtins.open", mocked_open):
          getattr(table, writer)("output.tex", **options)

        mocked_open.assert_called_once_with("output.tex", "w")
        mocked_open().write.assert_called_once_with(expected)

  def test_module_writer_preserves_embedded_newline_indentation(self):
    # Deliberately preserve the current behavior: outer indentation
    # prefixes the subtable string only once, not every embedded line.
    expected = linesep.join([
      r"  \begin{table}[!htbp]",
      r"    \centering",
      r"      \begin{subtable}[*]{\textwidth}",
      r"      \centering",
      r"      \begin{tabular}{c}",
      r"        A \\",
      r"        1 \\",
      r"      \end{tabular}",
      r"    \end{subtable}",
      r"  \end{table}",
    ])
    mocked_open = mock_open()
    with patch("builtins.open", mocked_open):
      write_latex_table(
          [PrintedTable({"A": [1]})],
          "output.tex",
          indentation_level=1,
          indentation_size=2,
      )

    mocked_open.assert_called_once_with("output.tex", "w")
    mocked_open().write.assert_called_once_with(expected)

if __name__ == '__main__':
  main()

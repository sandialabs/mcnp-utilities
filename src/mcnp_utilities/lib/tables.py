#!/usr/bin/env python3

from os import linesep, system, remove
from os.path import exists
from pandas import DataFrame as PandasDataFrame
from polars import DataFrame as PolarsDataFrame, Series as PolarsSeries, Object as PolarsObject
from uncertainties import ufloat
from typing import Union, Any


alignment_map = {
  '^' : 'c',
  '<' : 'l',
  '>'  : 'r'
}

special_chars = {
  '\\' : r'\textbackslash',
  '&'  : r'\&',
  '%'  : r'\%',
  '$'  : r'\$',
  '#'  : r'\#',
  '_'  : r'\_',
  '{'  : r'\{',
  '}'  : r'\}',
  '~'  : r'\textasciitilde',
  '^'  : r'\textasciicircum'
}

escape_special_chars_opts = ['none', 'headers', 'elements', 'all']

def to_ufloat_str(num) -> str:
  return fr'${num:.1uS}$'

def to_latex_scientific_notation(num) -> str:
  if isinstance(num, float):
    abcissa, exponent = f'{num:E}'.lower().split('e')
    abcissa = abcissa.strip('0')
    if int(exponent) == 0:
      exponent = '0'
    else:
      exponent = exponent.lstrip('+').lstrip('0') if int(exponent) > 0 else f'-{exponent.lstrip("-").lstrip("0")}'
  elif isinstance(num, str):
    if 'e' in num.lower():
      abcissa, exponent = num.lower().split('e')
      if exponent.startswith('+'):
        exponent = exponent[1:].lstrip('0')
      elif exponent.startswith('-'):
        exponent = f'-{exponent[1:].lstrip("0")}'
    else:
      return num
  return fr'${abcissa} \cdot 10^{{{exponent}}}$'

def to_latex_math(num_str) -> str:
  return fr'${num_str}$'

class PrintedTable:
  def __init__(
      self,
      df:             Union[dict, PandasDataFrame, PolarsDataFrame],
      title:          str         = '',
      alignment:      list[str]   = [],
      center_headers: bool        = False,
      column_formatter_dict: dict = {}
    ) -> None:
    self.title = title
    self.center_headers = center_headers
    if isinstance(df, dict):
      df = PandasDataFrame(df)

    if not isinstance(df, (PandasDataFrame, PolarsDataFrame)):
      raise TypeError("df must be a dict, pandas DataFrame, or polars DataFrame")

    headers = [str(column) for column in df.columns]
    if len(headers) != len(set(headers)):
      raise ValueError("Column names must be unique after conversion to strings")

    # Keep changes to column names internal to PrintedTable.
    self.df = (
      df.copy()
      if isinstance(df, PandasDataFrame)
      else df.clone()
    )
    self.df.columns = headers
    self.column_formatter_dict = column_formatter_dict
    self.reset_table()
    self.alignment = alignment if alignment else ['^'] * len(self.headers)

  def compute_column_widths(self):
    self.column_widths = [max([len(self.headers[j])] + [len(self.elements[i][j]) for i in range(self.nrows)]) for j in range(self.ncols)]

  def transpose(self, new_first_header=None):
    old_headers = list(self.df.columns)
    if not old_headers:
      raise ValueError("Cannot transpose a table with no columns")

    is_pandas = isinstance(self.df, PandasDataFrame)

    # Read columns independently to preserve their scalar types.
    columns = [
      self.df[c].tolist() if is_pandas else self.df[c].to_list()
      for c in old_headers
    ]

    first_header = (
      old_headers[0]
      if new_first_header is None
      else str(new_first_header)
    )
    new_headers = [first_header] + [str(value) for value in columns[0]]

    # Validate before modifying any table state.
    if len(new_headers) != len(set(new_headers)):
      raise ValueError(
        "Transposed column names must be unique after conversion to strings"
      )

    # Original column names become the first column.
    data = {first_header: old_headers[1:]}

    # Each original row becomes a column, excluding its header value.
    for i, header in enumerate(new_headers[1:]):
      data[header] = [column[i] for column in columns[1:]]

    # Preserve mixed scalar types rather than coercing them.
    if is_pandas:
      transposed = PandasDataFrame(data, dtype=object)
    else:
      transposed = PolarsDataFrame([
        PolarsSeries(name, values, dtype=PolarsObject)
        for name, values in data.items()
      ])

    self.df = transposed
    self.column_formatter_dict = {}
    self.reset_table()
    self.alignment = ["^"] * len(self.headers)

  def reset_table(self):
    self.headers = list(self.df.columns)
    self.column_formatter_dict = {
      c: self.column_formatter_dict.get(c, str)
      for c in self.headers
    }
    self.nrows, self.ncols = len(self.df), len(self.headers)

    is_pandas = isinstance(self.df, PandasDataFrame)
    self.elements = [
      [
        self.column_formatter_dict[c](
          self.df[c].iloc[i] if is_pandas else self.df[c][i]
        )
        for c in self.headers
      ]
      for i in range(self.nrows)
    ]
    self.compute_column_widths()

  def bold_headers(self):
    self.headers = [f'\\textbf{{{h}}}' for h in self.headers]
    self.compute_column_widths()

  def escape_special_chars(self, which='headers'):
    for special_char, replacement in special_chars.items():
      if (which == 'all') or (which == 'headers'):
        for j in range(self.ncols):
          self.headers[j] = self.headers[j].replace(special_char, replacement) if special_char in self.headers[j] else self.headers[j]
      if (which == 'all') or (which == 'elements'):
        for i in range(self.nrows):
          self.elements[i] = [ele.replace(special_char, replacement) if special_char in ele else ele for ele in self.elements[i]]
    self.compute_column_widths()

  def elements_in_math_mode(self):
    self.elements = [[f'${ele}$' for ele in self.elements[i]] for i in range(self.nrows)]
    self.compute_column_widths()

  def set_column(self, column: list[Any], index: int):
    if len(self.elements) != len(column):
      raise AssertionError(f'Column length ({len(column)}) must be the same as the number of rows in the table ({len(self.elements)})!')
    for i in range(len(self.elements)):
      self.elements[i][index] = column[i]
    self.compute_column_widths()

  def get_column(self, index):
    return [self.elements[i][index] for i in range(len(self.elements))]

  def _prepare_latex(
      self,
      table_type,
      escape_special_chars,
      elements_in_math_mode,
      bold_headers,
      hlines
    ) -> str:
    if table_type not in ['builtin', 'booktabs']:
      raise AssertionError(f'Unrecognized table type "{table_type}"!')

    if escape_special_chars not in escape_special_chars_opts:
      raise AssertionError(f'Argument "escape_special_chars" must be one of {escape_special_chars_opts}!')

    if escape_special_chars != 'none':
      self.escape_special_chars(escape_special_chars)
    if elements_in_math_mode:
      self.elements_in_math_mode()
    if bold_headers:
      self.bold_headers()

    bar_str = r" \hline" if hlines else ""
    if table_type == 'booktabs':
      if hlines:
        print('Warning: Argument "hlines" is ignored for booktabs tables!')
      bar_str = ""

    return bar_str

  def _latex_column_spec(self, table_type, outer_box) -> str:
    border = "|" if outer_box else ""
    separator = "|" if table_type == "builtin" else ""
    columns = separator.join(alignment_map[a] for a in self.alignment)
    return f"{border}{columns}{border}"

  def _latex_row(self, values, indent="", suffix="") -> str:
    cells = " & ".join(
      f"{values[j]:<{self.column_widths[j]}}"
      for j in range(self.ncols)
    )
    return indent + cells + r" \\" + suffix

  def _append_latex_rule(self, lines, position, table_type, outer_box, indent="") -> None:
    if table_type == "booktabs":
      rule = {
        "top": r"\toprule",
        "middle": r"\midrule",
        "bottom": r"\bottomrule",
      }[position]
      lines.append(indent + rule)
    elif outer_box and position != "middle":
      lines.append(indent + r"\hline")

  def _finish_latex(self, lines, indentation_level, indentation_size) -> str:
    self.reset_table()
    prefix = (" " * indentation_size) * indentation_level
    return linesep.join(f"{prefix}{line}" for line in lines)

  def to_latex_table(
      self,
      label:                   str  = '',
      indentation_level:       int  = 0,
      indentation_size:        int  = 2,
      tabular_env:             str  = 'tabular',
      tabular_env_opts:        str  = '',
      label_indentifier:       str  = 'tab',
      table_placement_options: str  = '!htbp',
      table_type:              str  = 'builtin',
      hlines:                  bool = False,
      outer_box:               bool = False,
      bold_headers:            bool = False,
      stretch:                 str  = '',
      resize:                  str  = None,
      standalone:              bool = False,
      escape_special_chars:    str  = 'headers',
      elements_in_math_mode:   bool = False
    ) -> str:

    bar_str = self._prepare_latex(
      table_type=table_type,
      escape_special_chars=escape_special_chars,
      elements_in_math_mode=elements_in_math_mode,
      bold_headers=bold_headers,
      hlines=hlines,
    )
    lines = []

    indent_level = 0

    if standalone:
      lines.append(r'\documentclass{standalone}')
      lines.append(r'\begin{document}')
    else:
      lines.append(f'\\begin{{table}}{f"[{table_placement_options}]" if table_placement_options else ""}')
      indent_level += 1
      if stretch:
        lines.append(rf'{" " * indentation_size * indent_level}\renewcommand{{\arraystretch}}{{{stretch}}}')
      lines.append(rf'{" " * indentation_size * indent_level}\centering')
      if self.title:
        lines.append(fr'{" " * indentation_size * indent_level}\caption{{{self.title}}}' + (fr'\label{{{label_indentifier}:{label}}}' if label else ''))
      else:
        if label:
          lines.append(rf'{" " * indentation_size * indent_level}\label{{{label_indentifier}:{label}}}')
    if resize is not None:
      lines.append(f'{" " * indentation_size * indent_level}\\resizebox{{{resize}\\textwidth}}{{!}}{{%')
      indent_level += 1
    column_spec = self._latex_column_spec(table_type, outer_box)
    tabular_options = f"[{tabular_env_opts}]" if tabular_env_opts else ""
    lines.append(
      f'{" " * indentation_size * indent_level}'
      f'\\begin{{{tabular_env}}}{tabular_options}{{{column_spec}}}'
    )
    indent_level += 1
    row_indent = " " * indentation_size * indent_level
    self._append_latex_rule(lines, "top", table_type, outer_box, row_indent)
    lines.append(self._latex_row(self.headers, row_indent, bar_str))
    self._append_latex_rule(lines, "middle", table_type, outer_box, row_indent)
    for i in range(self.nrows):
      suffix = bar_str if i + 1 != self.nrows else ""
      lines.append(self._latex_row(self.elements[i], row_indent, suffix))
    self._append_latex_rule(lines, "bottom", table_type, outer_box, row_indent)
    indent_level -= 1
    lines.append(f'{" " * indentation_size * indent_level}\\end{{{tabular_env}}}{"%" if resize is not None else ""}')
    indent_level -= 1
    if resize is not None:
      lines.append(f'{" " * indentation_size * indent_level}}}')
    if standalone:
      lines.append(r'\end{document}')
    else:
      lines.append(rf'\end{{table}}')

    return self._finish_latex(lines, indentation_level, indentation_size)

  def to_latex_subtable(
      self,
      width:                 str  = r'\textwidth',
      label:                 str  = '',
      tabular_env:           str  = 'tabular',
      tabular_env_opts:      str  = '',
      indentation_level:     int  = 0,
      indentation_size:      int  = 2,
      label_indentifier:     str  = 'stab',
      table_type:            str  = 'builtin',
      hlines:                bool = False,
      outer_box:             bool = False,
      bold_headers:          bool = False,
      stretch:               str  = '',
      escape_special_chars:  str  = 'headers',
      elements_in_math_mode: bool = False
    ) -> str:

    bar_str = self._prepare_latex(
      table_type=table_type,
      escape_special_chars=escape_special_chars,
      elements_in_math_mode=elements_in_math_mode,
      bold_headers=bold_headers,
      hlines=hlines,
    )
    lines = []

    lines.append(f'\\begin{{subtable}}[*]{{{width}}}')
    if stretch:
      lines.append(rf'  \renewcommand{{\arraystretch}}{{{stretch}}}')
    lines.append(rf'  \centering')
    if self.title:
      lines.append(fr'  \caption{{{self.title}}}' + (fr'\label{{{label_indentifier}:{label}}}' if label else ''))
    else:
      if label:
        lines.append(rf'  \label{{{label_indentifier}:{label}}}')
    column_spec = self._latex_column_spec(table_type, outer_box)
    tabular_options = f"[{tabular_env_opts}]" if tabular_env_opts else ""
    lines.append(
      f'  \\begin{{{tabular_env}}}{tabular_options}{{{column_spec}}}'
    )
    self._append_latex_rule(lines, "top", table_type, outer_box, "    ")
    lines.append(self._latex_row(self.headers, "    ", bar_str))
    self._append_latex_rule(lines, "middle", table_type, outer_box, "    ")
    for i in range(self.nrows):
      suffix = bar_str if i + 1 != self.nrows else ""
      lines.append(self._latex_row(self.elements[i], "    ", suffix))
    self._append_latex_rule(lines, "bottom", table_type, outer_box, "    ")
    lines.append(f'  \\end{{{tabular_env}}}')
    lines.append(rf'\end{{subtable}}')

    return self._finish_latex(lines, indentation_level, indentation_size)

  def to_latex_longtable(
      self,
      label:                   str  = '',
      indentation_level:       int  = 0,
      indentation_size:        int  = 2,
      label_indentifier:       str  = 'tab',
      table_placement_options: str  = 'c',
      table_type:              str  = 'builtin',
      hlines:                  bool = False,
      outer_box:               bool = False,
      bold_headers:            bool = False,
      copy_headers:            bool = False,
      stretch:                 str  = '',
      escape_special_chars:    str  = 'headers',
      elements_in_math_mode:   bool = False
    ) -> str:

    bar_str = self._prepare_latex(
      table_type=table_type,
      escape_special_chars=escape_special_chars,
      elements_in_math_mode=elements_in_math_mode,
      bold_headers=bold_headers,
      hlines=hlines,
    )
    lines = []

    column_spec = self._latex_column_spec(table_type, outer_box)
    placement = (
      f"[{table_placement_options}]" if table_placement_options else ""
    )
    lines.append(f'\\begin{{longtable}}{placement}{{{column_spec}}}')
    if stretch:
      lines.append(rf'  \renewcommand{{\arraystretch}}{{{stretch}}}')
    lines.append(rf'  \centering')
    if self.title:
      lines.append(fr'  \caption{{{self.title}}}' + (fr'\label{{{label_indentifier}:{label}}}' if label else ''))
    else:
      if label:
        lines.append(rf'  \label{{{label_indentifier}:{label}}}')
    self._append_latex_rule(lines, "top", table_type, outer_box, "  ")
    lines.append(self._latex_row(self.headers, "  ", bar_str))
    self._append_latex_rule(lines, "middle", table_type, outer_box, "  ")

    if copy_headers:
      lines.append(r"  \endfirsthead")
      self._append_latex_rule(lines, "top", table_type, outer_box, "  ")
      lines.append(self._latex_row(self.headers, "  ", bar_str))
      self._append_latex_rule(lines, "middle", table_type, outer_box, "  ")
      lines.append(r"  \endhead")

    for i in range(self.nrows):
      suffix = bar_str if i + 1 != self.nrows else ""
      lines.append(self._latex_row(self.elements[i], "  ", suffix))

    self._append_latex_rule(lines, "bottom", table_type, outer_box, "  ")
    lines.append(rf'\end{{longtable}}')

    return self._finish_latex(lines, indentation_level, indentation_size)

  def write_latex_table(self, out_file, **kwargs) -> None:
    with open(out_file, 'w') as f:
      f.write(self.to_latex_table(**kwargs))

  def write_latex_subtable(self, out_file, **kwargs) -> None:
    with open(out_file, 'w') as f:
      f.write(self.to_latex_subtable(**kwargs))

  def write_latex_longtable(self, out_file, **kwargs) -> None:
    with open(out_file, 'w') as f:
      f.write(self.to_latex_longtable(**kwargs))

  def create_pdf_table(self, out_file_base, **kwargs) -> None:
    self.write_latex_table(f'{out_file_base}.tex', standalone=True, **kwargs)
    system(f'pdflatex {out_file_base}.tex > /dev/null')
    for fyle in [f'{out_file_base}.fls', f'{out_file_base}.fdb_latexmk', f'{out_file_base}.log', f'{out_file_base}.aux', f'{out_file_base}.tex']:
      if exists(fyle):
        remove(fyle)

  def _text_border(self, left, fill, separator, right) -> str:
    parts = "".join(
      fill * (width + 2) + separator
      for width in self.column_widths
    )
    return (left + parts)[:-1] + right

  def __str__(self) -> str:
    lines = []

    # Create table header
    table_header = '│'
    for i, header in enumerate(self.headers):
      table_header += f' {header:{self.alignment[i] if not self.center_headers else "^"}{self.column_widths[i]}} ┆'
    table_header = table_header[:-1] + '│'
    table_width = len(table_header)

    # Print title and top border
    if self.title:
      lines.append(f'{self.title:^{table_width}}')
    lines.append(self._text_border('┌', '─', '┬', '┐'))

    # Print the header and divider
    lines.append(table_header)
    lines.append(self._text_border('╞', '═', '╪', '╡'))

    # Print the body
    for i in range(self.nrows):
      line = '│'
      for j in range(self.ncols):
        line += f' {self.elements[i][j]:{self.alignment[j]}{self.column_widths[j]}} ┆'
      line = line[:-1] + '│'
      lines.append(line)

    lines.append(self._text_border('└', '─', '┴', '┘'))
    return linesep.join(lines)

def write_latex_table(
    tables:                  list[PrintedTable],
    out_file:                str,
    stab_kwargs:             Union[list[dict], dict] = [],
    indentation_level:       int                     = 0,
    indentation_size:        int                     = 2,
    title:                   str                     = '',
    label:                   str                     = '',
    table_placement_options: str                     = '!htbp',
    stretch:                 str                     = ''
  ) -> None:
  lines = []
  lines.append(f'\\begin{{table}}{f"[{table_placement_options}]" if table_placement_options else ""}')
  if stretch:
    lines.append(rf'  \renewcommand{{\arraystretch}}{{{stretch}}}')
  lines.append(rf'  \centering')
  if title:
    lines.append(fr'  \caption{{{title}}}')
  if label:
    lines.append(rf'  \label{{tab:{label}}}')
  for i, table in enumerate(tables):
    if stab_kwargs:
      if isinstance(stab_kwargs, list):
        lines.append(table.to_latex_subtable(**stab_kwargs[i], indentation_level=indentation_level+1, indentation_size=indentation_size))
      elif isinstance(stab_kwargs, dict):
        lines.append(table.to_latex_subtable(**stab_kwargs, indentation_level=indentation_level+1, indentation_size=indentation_size))
    else:
      lines.append(table.to_latex_subtable(indentation_level=indentation_level+1, indentation_size=indentation_size))
  lines.append(rf'\end{{table}}')
  with open(out_file, 'w') as f:
    prefix = (" " * indentation_size) * indentation_level
    f.write(linesep.join(f"{prefix}{line}" for line in lines))

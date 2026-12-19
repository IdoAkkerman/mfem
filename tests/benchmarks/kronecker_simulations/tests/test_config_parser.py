"""Isolated unit tests for Part 1: ConfigParser and all four TOML schemas."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Literal

import pytest

from kronecker_simulations.config_parser import (
    ConfigError,
    describe_schema,
    load_toml_file,
    opt,
    parse_dataclass,
    resolve_config_path,
    resolve_style_path,
    validate_readonly_sql,
)
from kronecker_simulations.schemas.plots_schema import (
    AxisLimit,
    ChartOptions,
    load_plots_config,
)
from kronecker_simulations.schemas.program_schema import load_program_config
from kronecker_simulations.schemas.runs_schema import (
    expand_runs_config,
    expand_value_shortcut,
    load_runs_config,
)
from kronecker_simulations.schemas.style_schema import load_style_config


@dataclasses.dataclass(frozen=True)
class DummyLineOptions(ChartOptions):
    xscale: Literal["linear", "log"] = opt("linear", aliases=("x_scale",), help="X scale.")
    yscale: Literal["linear", "log"] = opt("linear", aliases=("y_scale",), help="Y scale.")
    ylim: tuple[AxisLimit, AxisLimit] | None = opt(None, help="Optional [ymin, ymax].")
    min_points: int = opt(2, min_val=1, help="Minimum points per curve.")


@dataclasses.dataclass(frozen=True)
class DummyTableOptions(ChartOptions):
    write_markdown: bool = opt(True, help="Also emit a Markdown table.")


DUMMY_CHARTS = {
    "line": DummyLineOptions,
    "table": DummyTableOptions,
}


def test_load_toml_rejects_binary_file(tmp_path: Path) -> None:
    elf = tmp_path / "binary_exec"
    elf.write_bytes(b"\x7fELF\x02\x01\x01\x00" + b"\x80" * 32)
    with pytest.raises(ConfigError, match="Not a valid UTF-8 TOML"):
        load_toml_file(elf)


def test_parse_dataclass_strict_bool_vs_int_and_bounds() -> None:
    @dataclasses.dataclass(frozen=True)
    class Sample:
        count: int = opt(1, min_val=1, max_val=10)
        ratio: float = opt(0.5, exclusive_min=0.0, max_val=1.0)
        flag: bool = opt(False)
        mode: Literal[1, "auto"] = opt("auto")

    parsed = parse_dataclass(Sample, {"count": 5, "ratio": 1, "flag": True, "mode": 1})
    assert parsed == Sample(count=5, ratio=1.0, flag=True, mode=1)

    with pytest.raises(ConfigError, match="Expected int"):
        parse_dataclass(Sample, {"count": True})
    with pytest.raises(ConfigError, match="Expected float"):
        parse_dataclass(Sample, {"ratio": True})
    with pytest.raises(ConfigError, match="Invalid value True"):
        parse_dataclass(Sample, {"mode": True})

    with pytest.raises(ConfigError, match=">= 1"):
        parse_dataclass(Sample, {"count": 0})
    with pytest.raises(ConfigError, match="> 0.0"):
        parse_dataclass(Sample, {"ratio": 0.0})


def test_parse_dataclass_unknown_key_typo_hint() -> None:
    @dataclasses.dataclass(frozen=True)
    class Sample:
        xscale: str = opt("linear")

    with pytest.raises(ConfigError, match="Did you mean 'xscale'"):
        parse_dataclass(Sample, {"xscal": "log"})


def test_parse_dataclass_aliases_and_conflict_detection() -> None:
    @dataclasses.dataclass(frozen=True)
    class Sample:
        linewidth: float = opt(1.5, aliases=("lw",), min_val=0.1)

    assert parse_dataclass(Sample, {"lw": 2.5}).linewidth == 2.5
    with pytest.raises(ConfigError, match="Duplicate option"):
        parse_dataclass(Sample, {"linewidth": 2.0, "lw": 2.5})


def test_describe_schema_exposes_types_bounds_choices_and_aliases() -> None:
    docs = {d.name: d for d in describe_schema(DummyLineOptions)}
    assert docs["xscale"].choices == ("linear", "log")
    assert docs["xscale"].aliases == ("x_scale",)
    assert docs["min_points"].bounds == ">= 1"
    assert docs["xlabel"].aliases == ("x_label",)
    assert docs["min_points"].default_repr == "2"


def test_validate_readonly_sql_allows_select_and_with_rejects_mutations() -> None:
    assert validate_readonly_sql("-- comment\nSELECT x, y FROM runs").startswith("--")
    assert validate_readonly_sql("WITH cte AS (SELECT 1) SELECT * FROM cte").startswith("WITH")
    assert "DELETE" in validate_readonly_sql("SELECT 'DELETE' AS label FROM runs")

    for bad in (
        "",
        "DROP TABLE runs",
        "SELECT 1; DROP TABLE runs",
        "DELETE FROM runs",
        "PRAGMA table_info(runs)",
    ):
        with pytest.raises(ValueError):
            validate_readonly_sql(bad)


def test_config_path_and_implicit_global_style_resolution(tmp_path: Path) -> None:
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "style.global.toml").write_text("[theme]\ndpi = 300\n", encoding="utf-8")
    (cfg_dir / "style.slides.toml").write_text("[theme]\ndpi = 150\n", encoding="utf-8")
    (cfg_dir / "runs.local.toml").write_text("", encoding="utf-8")

    assert resolve_style_path(None, cfg_dir) == cfg_dir / "style.global.toml"
    assert resolve_style_path("slides", cfg_dir) == cfg_dir / "style.slides.toml"
    assert resolve_config_path("local", "runs", cfg_dir) == cfg_dir / "runs.local.toml"

    with pytest.raises(ConfigError, match="Available style configs"):
        resolve_style_path("missing", cfg_dir)


def test_style_schema_loads_aliases_series_and_rejects_bad_color(tmp_path: Path) -> None:
    style_file = tmp_path / "style.global.toml"
    style_file.write_text(
        """
[theme]
preset = "paper"
dpi = 300
palette = "okabe_ito"

[aliases]
p = "Polynomial order ($p$)"
num_free_dofs = "Free DoFs ($N$)"

[series."kronecker-fd"]
label = "Kronecker-FD"
color = "blue"
ls = "-"
lw = 2.2
marker = "o"

[stages.solve]
label = "Krylov Solve"
color = "#009E73"
""",
        encoding="utf-8",
    )
    cfg = load_style_config(style_file)
    assert cfg.aliases["p"] == "Polynomial order ($p$)"
    assert cfg.series["kronecker-fd"].linestyle == "-"
    assert cfg.series["kronecker-fd"].linewidth == 2.2
    assert cfg.stages["solve"].color == "#009E73"

    bad_style = tmp_path / "style.bad.toml"
    bad_style.write_text('[series.a]\ncolor = "not_a_real_color"\n', encoding="utf-8")
    with pytest.raises(ConfigError, match="Invalid color"):
        load_style_config(bad_style)


def test_program_schema_validates_presets_and_views(tmp_path: Path) -> None:
    prog_file = tmp_path / "program.nurbs.toml"
    prog_file.write_text(
        """
[cli]
out_file_flag = "--out-file"
allowlist = ["mesh", "order", "prec"]

[presets]
precs = ["none", "kronecker-fd"]

[views]
runs_ok_v = "SELECT * FROM runs WHERE status = 'ok'"
""",
        encoding="utf-8",
    )
    prog = load_program_config(prog_file)
    assert prog.presets["precs"] == ["none", "kronecker-fd"]
    assert "runs_ok_v" in prog.views

    bad_view = tmp_path / "program.bad.toml"
    bad_view.write_text('[views]\nevil = "DROP TABLE runs"\n', encoding="utf-8")
    with pytest.raises(ConfigError, match="SELECT or WITH"):
        load_program_config(bad_view)


def test_value_shortcuts_ranges_log10_pow2_and_presets() -> None:
    presets = {"orders": [2, 4, 6]}
    assert expand_value_shortcut("2..6:2", presets) == [2, 4, 6]
    assert expand_value_shortcut("6..2:-2", presets) == [6, 4, 2]
    assert expand_value_shortcut("pow2(2..4)", presets) == [4, 8, 16]
    assert expand_value_shortcut("@orders", presets) == [2, 4, 6]

    tols = expand_value_shortcut("log10(-4..-8:-2)", presets)
    assert tols == pytest.approx([1e-4, 1e-6, 1e-8])

    with pytest.raises(ConfigError, match="moves away"):
        expand_value_shortcut("2..6:-1", presets)
    with pytest.raises(ConfigError, match="Did you mean '@orders'"):
        expand_value_shortcut("@orderz", presets)


def test_runs_schema_path_aliases_global_excludes_and_strict_cli(tmp_path: Path) -> None:
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "program.demo.toml").write_text(
        """
[cli]
allowlist = ["mesh", "order", "assembly"]

[presets]
orders = [2, 4]
""",
        encoding="utf-8",
    )
    runs_file = cfg_dir / "runs.demo.toml"
    runs_file.write_text(
        """
[experiment]
name = "demo_run"
executable = "build/solver"
program = "demo"
timeout_sec = 10.0
strict_cli = true
metadata_keys = ["tag"]

[path_aliases.mesh]
affine = "meshes/square.mesh"
dist = "meshes/dist.mesh"

[path_metadata.mesh.affine]
separable = true

[path_metadata.mesh.dist]
separable = false

[defaults]
tag = "v1"

[[exclude]]
separable = false
assembly = "kronecker"

[[sweeps]]
name = "grid"
mesh = ["affine", "dist"]
order = "@orders"
assembly = ["legacy", "kronecker"]
""",
        encoding="utf-8",
    )

    runs_cfg, prog_cfg = load_runs_config(runs_file, configs_dir=cfg_dir)
    expanded = expand_runs_config(runs_cfg, prog_cfg)
    assert len(expanded) == 6
    for case in expanded:
        assert "separable" not in case.cli_params
        assert "tag" not in case.cli_params
        assert case.metadata["tag"] == "v1"
        assert case.metadata["mesh_name"] in ("affine", "dist")
        assert not (
            case.metadata["separable"] is False
            and case.cli_params["assembly"] == "kronecker"
        )


def test_runs_schema_detects_conflicting_duplicate_metadata(tmp_path: Path) -> None:
    runs_file = tmp_path / "runs.conflict.toml"
    runs_file.write_text(
        """
[experiment]
name = "conflict"
executable = "bin/x"
metadata_keys = ["label"]

[[sweeps]]
name = "s1"
order = 2
label = "A"

[[sweeps]]
name = "s2"
order = 2
label = "B"
""",
        encoding="utf-8",
    )
    runs_cfg, prog_cfg = load_runs_config(runs_file)
    with pytest.raises(ConfigError, match="Conflicting duplicate CLI parameters"):
        expand_runs_config(runs_cfg, prog_cfg)


def test_plots_schema_typed_parsing_defaults_and_aliases(tmp_path: Path) -> None:
    plots_file = tmp_path / "plots.main.toml"
    plots_file.write_text(
        """
out_dir = "plots"
tables_dir = "tables"

[defaults]
dpi = 300
xlabel = "Default X"

[[plots]]
name = "p1"
kind = "line"
tags = ["scaling"]
x_scale = "log"
y_scale = "log"
x_label = "Custom X"
ylim = [0.0, "auto"]
sql = "SELECT x, y FROM runs_ok"

[plots.series.fd]
color = "blue"
lw = 2.0

[plots.aliases]
p = "Degree $p$"

[[plots]]
name = "t1"
kind = "table"
sql = "SELECT row_key, col_key, val FROM runs_ok"
""",
        encoding="utf-8",
    )
    cfg = load_plots_config(plots_file, DUMMY_CHARTS)
    assert cfg.style is None
    assert len(cfg.plots) == 2

    p1 = cfg.plots[0]
    assert isinstance(p1.options, DummyLineOptions)
    assert p1.options.xscale == "log"
    assert p1.options.xlabel == "Custom X"
    assert p1.options.dpi == 300
    assert p1.options.ylim == (0.0, "auto")
    assert p1.series["fd"].linewidth == 2.0
    assert p1.aliases["p"] == "Degree $p$"

    t1 = cfg.plots[1]
    assert isinstance(t1.options, DummyTableOptions)
    assert t1.options.write_markdown is True


def test_plots_schema_rejects_duplicate_targets_and_unknown_kind(tmp_path: Path) -> None:
    dup = tmp_path / "plots.dup.toml"
    dup.write_text(
        """
[[plots]]
name = "same"
kind = "line"
sql = "SELECT x, y FROM runs"

[[plots]]
name = "same"
kind = "line"
sql = "SELECT x, y FROM runs"
""",
        encoding="utf-8",
    )
    with pytest.raises(ConfigError, match="Duplicate output target"):
        load_plots_config(dup, DUMMY_CHARTS)

    bad_kind = tmp_path / "plots.badkind.toml"
    bad_kind.write_text(
        """
[[plots]]
name = "p1"
kind = "lin"
sql = "SELECT x, y FROM runs"
""",
        encoding="utf-8",
    )
    with pytest.raises(ConfigError, match="Did you mean 'line'"):
        load_plots_config(bad_kind, DUMMY_CHARTS)

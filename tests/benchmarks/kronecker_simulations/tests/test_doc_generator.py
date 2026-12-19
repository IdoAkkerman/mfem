"""Isolated unit tests for DocGenerator (verifies dynamic introspection & aliases)."""

from __future__ import annotations

import dataclasses
from pathlib import Path

from kronecker_simulations.config_parser import opt
from kronecker_simulations.data_query import ChartData, InputContract
from kronecker_simulations.doc_generator import generate_all_docs, write_all_docs
from kronecker_simulations.renderers.registry import (
    ChartPlugin,
    _REGISTRY,
    register_chart,
)
from kronecker_simulations.schemas.plots_schema import ChartOptions
from kronecker_simulations.schemas.style_schema import StyleConfig
from kronecker_simulations.style_resolver import StyleResolver


def test_generate_all_docs_contains_schemas_plugins_and_aliases() -> None:
    style = StyleConfig(
        aliases={
            "p": "Polynomial order ($p$)",
            "num_free_dofs": "Free DoFs ($N$)",
        }
    )
    docs = generate_all_docs(style)
    assert set(docs) == {
        "RUNS_TOML.md",
        "PROGRAM_TOML.md",
        "STYLE_TOML.md",
        "PLOTS_TOML.md",
    }

    assert "Polynomial order ($p$)" in docs["STYLE_TOML.md"]
    assert "Free DoFs ($N$)" in docs["PLOTS_TOML.md"]

    assert "`x_scale`" in docs["PLOTS_TOML.md"]
    assert "`ls`" in docs["STYLE_TOML.md"]
    assert "`lw`" in docs["STYLE_TOML.md"]

    for kind in ("line", "bar", "stacked", "table"):
        assert f'Chart Kind: `"{kind}"`' in docs["PLOTS_TOML.md"]

    assert "log10(-4..-10:-2)" in docs["RUNS_TOML.md"]
    assert "`timeout_sec`" in docs["RUNS_TOML.md"]
    assert "`out_file_flag`" in docs["PROGRAM_TOML.md"]


def test_new_chart_plugin_automatically_appears_in_docs(tmp_path: Path) -> None:
    @dataclasses.dataclass(frozen=True)
    class DummyHeatmapOptions(ChartOptions):
        colormap: str = opt("viridis", aliases=("cmap",), help="Colormap name.")

    @register_chart("dummy_heatmap")
    class DummyHeatmapPlugin(ChartPlugin[DummyHeatmapOptions]):
        description = "Synthetic test heatmap plugin."
        options_cls = DummyHeatmapOptions
        contract = InputContract(required=("x", "y", "z"), optional=("facet",))

        def render(
            self,
            data: ChartData,
            opts: DummyHeatmapOptions,
            style: StyleResolver,
            out_path: Path,
        ) -> list[Path]:
            return []

    try:
        written = write_all_docs(tmp_path)
        assert len(written) == 4
        plots_md = (tmp_path / "PLOTS_TOML.md").read_text(encoding="utf-8")
        assert 'Chart Kind: `"dummy_heatmap"`' in plots_md
        assert "`colormap`" in plots_md
        assert "`cmap`" in plots_md
        assert "`z`" in plots_md
    finally:
        _REGISTRY.pop("dummy_heatmap", None)

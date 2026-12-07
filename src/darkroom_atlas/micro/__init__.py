"""Microscope mode (spec D1 2.7.2): explicit grains, per-grain development, coverage rendering
and apertures."""

from darkroom_atlas.micro.develop import develop_grains, develop_patch
from darkroom_atlas.micro.grains import GrainSet, place_grains
from darkroom_atlas.micro.measure import aperture_transmittances, micro_granularity
from darkroom_atlas.micro.render import render_coverage

__all__ = [
    "GrainSet",
    "aperture_transmittances",
    "develop_grains",
    "develop_patch",
    "micro_granularity",
    "place_grains",
    "render_coverage",
]

"""Tests for specifying a different symbol size at each location."""

from pathlib import Path

import numpy as np
import pytest
from PIL import Image
from pyresample import create_area_def

from pycoast import ContourWriterAGG, ContourWriterPIL


@pytest.fixture
def area():
    """Create a small grid for image coordinates."""
    return create_area_def("grid", "EPSG:4326", shape=(100, 200), area_extent=(-10, -5, 10, 5))


@pytest.mark.parametrize("writer_cls", [ContourWriterPIL, ContourWriterAGG])
@pytest.mark.parametrize("sizes", [[4, 8, 12], np.array([4, 8, 12])])
def test_per_point_sizes(area, writer_cls, sizes):
    """Match separate draws even when the middle point lies off the image."""
    writer = writer_cls()
    points = [((12, 20), None), ((220, 20), None), ((50, 20), None)]
    actual = Image.new("RGB", (200, 100), "white")
    expected = actual.copy()
    options = dict(font_file=None, coord_ref="image", fill="red")
    writer.add_points(actual, area, points, ptsize=sizes, **options)
    for point, size in zip(points, sizes):
        writer.add_points(expected, area, [point], ptsize=int(size), **options)
    assert actual.tobytes() == expected.tobytes()


def test_per_point_labels(area):
    """Place labels relative to each symbol, including text-only points."""
    writer = ContourWriterPIL()
    points = [((10, 10), "City"), ((10, 60), "Label")]
    actual = Image.new("RGB", (200, 100), "white")
    expected = actual.copy()
    font = str(Path(__file__).parent / "test_data" / "DejaVuSerif.ttf")
    writer.add_points(actual, area, points, font, ptsize=[12, 0], coord_ref="image")
    for point, size in zip(points, [12, 0]):
        writer.add_points(expected, area, [point], font, ptsize=size, coord_ref="image")
    assert actual.tobytes() == expected.tobytes()


@pytest.mark.parametrize("sizes", [[4], [4, 8, 10], [[4], [8]], [-1, 2], [4, np.nan], [1, np.inf], [2, "a"]])
def test_invalid_point_sizes(area, sizes):
    """Reject invalid sizes before drawing any symbols."""
    image = Image.new("RGB", (200, 100), "white")
    original = image.tobytes()
    points = [((10, 10), None), ((60, 60), None)]
    with pytest.raises(ValueError, match="ptsize"):
        ContourWriterPIL().add_points(image, area, points, None, ptsize=sizes, coord_ref="image")
    assert image.tobytes() == original

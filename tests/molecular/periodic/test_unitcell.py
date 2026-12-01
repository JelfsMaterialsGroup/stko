from pathlib import Path

import numpy as np
import pytest

import stko


@pytest.mark.parametrize(
    ("unit", "scale"),
    [
        ("angs", 1.0),
        ("bohr", 0.5291772105638411),
    ],
)
def test_with_cell_from_turbomole_lattice(
    tmp_path: Path,
    unit: str,
    scale: float,
) -> None:
    coord_file = tmp_path / "coord"
    coord_file.write_text(
        "$coord\n"
        "  0.0 0.0 0.0 c\n"
        "$periodic 3\n"
        f"$lattice {unit}\n"
        "  10.0  0.0  0.0\n"
        "   0.0 12.0  0.0\n"
        "   0.0  0.0 15.0\n"
        "$end\n",
        encoding="utf-8",
    )

    unit_cell = stko.UnitCell(
        vector_1=np.array([1.0, 0.0, 0.0]),
        vector_2=np.array([0.0, 1.0, 0.0]),
        vector_3=np.array([0.0, 0.0, 1.0]),
    ).with_cell_from_turbomole(coord_file)

    assert np.allclose(
        unit_cell.get_vector_1(),
        np.array([10.0, 0.0, 0.0]) * scale,
    )
    assert np.allclose(
        unit_cell.get_vector_2(),
        np.array([0.0, 12.0, 0.0]) * scale,
    )
    assert np.allclose(
        unit_cell.get_vector_3(),
        np.array([0.0, 0.0, 15.0]) * scale,
    )

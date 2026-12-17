"""Legacy preshots are converted explicitly, not silently treated as the new basis convention."""

from __future__ import annotations

import sys
from copy import deepcopy
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
import scipy.linalg
from rtgsfit import data_dictionary as dd
from rtgsfit.constants import MU_0
from rtgsfit.database_readers.rtgsfit_mdsplus import RtgsfitMdsplusReader
from rtgsfit.database_readers.rtgsfit_mdsplus import read_mdsplus_nodes
from rtgsfit.preshot import LEGACY_FIT_GREENS
from rtgsfit.preshot import LEGACY_POISSON_NODES
from rtgsfit.preshot import LEGACY_PRESHOT_NAMES
from rtgsfit.preshot import Preshot
from rtgsfit.preshot import PreshotError
from rtgsfit.preshot import migrate_legacy_preshot
from rtgsfit.preshot import poisson_apply
from rtgsfit.preshot import poisson_stencil
from rtgsfit.settings import load_settings


def transposed_fit_greens(groups: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Store the fit Greens functions in their original A_* [source, N_FIT_TARGET] layout."""
    for (group, name), old_name in LEGACY_FIT_GREENS.items():
        groups[group][old_name] = np.ascontiguousarray(np.asarray(groups[group].pop(name)).T)
    return groups


def legacy_groups(preshot: Preshot) -> dict[str, dict[str, Any]]:
    groups = transposed_fit_greens(deepcopy(preshot.groups))
    # Recreate the old analytic Wb/rad contract, including its unweighted flux-loop rows.
    n_loop = preshot.sizes["N_FLUX_LOOP"]
    groups["POISSON"]["RHS_SCALE"] /= 2.0 * np.pi
    groups["GRID"]["G_COIL"] /= 2.0 * np.pi
    groups["GRID"]["G_PASSIVE"] /= 2.0 * np.pi
    groups["CONSTRAINT"]["G_COIL"][:n_loop] /= 2.0 * np.pi
    groups["FIT"]["WEIGHT"][:n_loop] *= 2.0 * np.pi
    for (group, name), old_name in LEGACY_PRESHOT_NAMES.items():
        groups[group][old_name] = groups[group].pop(name)
    groups["GRID"]["INV_MU0_R"] = 1.0 / (groups["GRID"]["R_FLAT"] * MU_0)
    groups["FIT"]["X_VEC_NAMES"][1] = "FF_PRIME"
    del groups["INFO"]["MU0"]
    del groups["INFO"]["PSI_TO_WB"]
    return groups


def test_legacy_preshot_has_the_same_compiled_contract(analytic_preshot: Preshot) -> None:
    old = legacy_groups(analytic_preshot)
    old["INFO"]["SETTINGS"] = "<parameters><legacy_settings/></parameters>"
    migrated = Preshot.from_nested(old)
    assert migrated.content_hash() != analytic_preshot.content_hash()
    np.testing.assert_allclose(
        migrated["POISSON:RHS_SCALE"] * migrated["INFO:PSI_TO_WB"],
        analytic_preshot["POISSON:RHS_SCALE"],
    )
    assert migrated["INFO:PSI_TO_WB"] == 2 * np.pi
    assert migrated["FIT:DOF_NAMES"][1] == "FF_PRIME_MU0"
    assert "N_X_VEC" in old["SIZES"]  # Original data was not mutated.
    assert migrated["INFO:SETTINGS"] == old["INFO"]["SETTINGS"]


def test_preshot_without_dof_units_requires_rebuild(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    del old["FIT"]["DOF_UNITS"]
    with pytest.raises(PreshotError, match="rebuild the preshot"):
        Preshot.from_nested(old)


def test_preshot_without_ip_sign_is_for_positive_current(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    old["SETTINGS"]["IP_SIGN"] = np.float64(-1.0)
    assert Preshot.from_nested(old)["SETTINGS:IP_SIGN"] == -1.0
    del old["SETTINGS"]["IP_SIGN"]
    assert Preshot.from_nested(old)["SETTINGS:IP_SIGN"] == 1.0


def test_ip_sign_must_be_plus_or_minus_one(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    old["SETTINGS"]["IP_SIGN"] = np.float64(0.0)
    with pytest.raises(PreshotError, match="IP_SIGN must be"):
        Preshot.from_nested(old)


def test_unknown_legacy_units_are_rejected(analytic_preshot: Preshot) -> None:
    old = legacy_groups(analytic_preshot)
    old["INFO"]["SOURCE"] = "unknown model"
    with pytest.raises(PreshotError, match="unknown legacy flux"):
        Preshot.from_nested(old)


def test_unsupported_legacy_permeability_is_rejected(analytic_preshot: Preshot) -> None:
    old = legacy_groups(analytic_preshot)
    old["GRID"]["INV_MU0_R"] *= 2
    with pytest.raises(PreshotError, match="mu0 convention"):
        Preshot.from_nested(old)


def test_coefficient_named_preshot_is_renamed_without_rescaling(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    old["SIZES"]["N_FIT_COEF"] = old["SIZES"].pop("N_FIT_DOF")
    old["FIT"]["COEF_NAMES"] = old["FIT"].pop("DOF_NAMES")
    migrated = Preshot.from_nested(old)
    assert migrated.content_hash() == analytic_preshot.content_hash()
    assert migrated["FIT:DOF_NAMES"] == analytic_preshot["FIT:DOF_NAMES"]
    assert "N_FIT_COEF" in old["SIZES"]
    assert "DOF_NAMES" not in old["FIT"]


def test_ambiguous_coefficient_named_preshot_is_rejected(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    old["SIZES"]["N_FIT_COEF"] = old["SIZES"]["N_FIT_DOF"]
    with pytest.raises(PreshotError, match="ambiguous"):
        Preshot.from_nested(old)


def test_transposed_fit_greens_are_migrated(analytic_preshot: Preshot) -> None:
    old = transposed_fit_greens(deepcopy(analytic_preshot.groups))
    migrated = Preshot.from_nested(old)
    assert migrated.content_hash() == analytic_preshot.content_hash()
    assert migrated["FIT:G_GRID"].shape == (analytic_preshot.sizes["N_FIT_TARGET"], analytic_preshot.sizes["N_GRID"])
    assert "A_GRID" in old["FIT"]  # Original data was not mutated.
    assert "G_GRID" not in old["FIT"]


def test_ambiguous_fit_greens_are_rejected(analytic_preshot: Preshot) -> None:
    old = deepcopy(analytic_preshot.groups)
    old["FIT"]["A_GRID"] = old["FIT"]["G_GRID"].T
    with pytest.raises(PreshotError, match="ambiguous"):
        Preshot.from_nested(old)


def test_mapping_rename_preserves_axes_and_rejects_mixed_names(analytic_preshot: Preshot) -> None:
    old = analytic_preshot.to_nested()["PRESHOT"]
    old["CONSTRAINT"]["REPLACEMENT"] = old["CONSTRAINT"].pop("SIGNAL2CON")
    with pytest.raises(PreshotError, match="incomplete signal mappings"):
        Preshot.from_nested(old)
    old["COIL"]["SIGNAL2COIL"] = old["COIL"].pop("SIGNAL2CUR")
    assert Preshot.from_nested(old).content_hash() == analytic_preshot.content_hash()
    assert "SIGNAL2CUR" not in old["COIL"]
    old["COIL"]["SIGNAL2CUR"] = old["COIL"]["SIGNAL2COIL"]
    with pytest.raises(PreshotError, match="ambiguous"):
        Preshot.from_nested(old)


@pytest.mark.parametrize("legacy", [False, True])
def test_thin_reader_requests_only_stored_nodes(
    analytic_preshot: Preshot, monkeypatch: pytest.MonkeyPatch, legacy: bool
) -> None:
    stored = legacy_groups(analytic_preshot) if legacy else analytic_preshot.to_nested()["PRESHOT"]
    if legacy:
        stored["CONSTRAINT"]["REPLACEMENT"] = stored["CONSTRAINT"].pop("SIGNAL2CON")
        stored["COIL"]["SIGNAL2COIL"] = stored["COIL"].pop("SIGNAL2CUR")

    class Connection:
        def __init__(self, server: str) -> None:
            pass

        def __enter__(self) -> Connection:
            return self

        def __exit__(self, *args: object) -> None:
            pass

        def openTree(self, tree: str, pulse: int) -> None:
            pass

        def get(self, expression: str) -> SimpleNamespace:
            if expression.startswith("getnci("):
                group = expression.split(".PRESHOT.")[1].split(":")[0]
                return SimpleNamespace(data=lambda: list(stored[group]))
            key = expression.split("RUN21.")[1].replace(":", ".")
            value = dd.nested_get({"PRESHOT": stored}, tuple(key.split(".")))
            return SimpleNamespace(data=lambda: value)

    monkeypatch.setitem(sys.modules, "MDSplus", None)
    monkeypatch.setitem(sys.modules, "mdsthin", SimpleNamespace(Connection=Connection))
    settings = load_settings("st40_tepcs").copy_with({
        "preshot/rtgsfit_mdsplus/run_name": "RUN21",
        "preshot/rtgsfit_mdsplus/legacy_schema": legacy,
    })  # fmt: skip
    actual = RtgsfitMdsplusReader().read_preshot(settings)
    assert actual.content_hash() == Preshot.from_nested(stored).content_hash()
    if not legacy:
        stored["COIL"]["SIGNAL2COIL"] = stored["COIL"].pop("SIGNAL2CUR")
        with pytest.raises(PreshotError, match="incomplete signal mappings"):
            RtgsfitMdsplusReader().read_preshot(settings)


def legacy_lu_bands(r_plus: np.ndarray, r_minus: np.ndarray, n_z: int) -> dict[str, np.ndarray]:
    """POISSON nodes of a preshot written before R_PLUS, R_MINUS: the banded LU factors of the operator."""
    n_r = len(r_plus)
    n_grid = n_r * n_z
    matrix = np.column_stack(
        [poisson_apply(r_plus, r_minus, column.reshape(n_z, n_r)).ravel() for column in np.eye(n_grid)]
    )
    lu, pivots = scipy.linalg.lu_factor(matrix)
    permutation = np.arange(n_grid)
    for i, pivot in enumerate(pivots):
        permutation[i], permutation[pivot] = permutation[pivot], permutation[i]
    rows = np.arange(n_grid)[:, np.newaxis]
    lower_columns = rows - n_r + np.arange(n_r)
    upper_columns = rows + np.arange(n_r + 2)
    lower_band = np.where(lower_columns >= 0, lu[rows, np.clip(lower_columns, 0, n_grid - 1)], 0.0)
    upper_band = np.where(upper_columns < n_grid, lu[rows, np.clip(upper_columns, 0, n_grid - 1)], 0.0)
    upper_band[:, 0] = 1.0 / upper_band[:, 0]
    return {"LOWER_BAND": lower_band, "UPPER_BAND": upper_band, "PERMUTATION": permutation.astype(np.int32)}


@pytest.mark.parametrize("operator", ["grad_shafranov", "laplacian"])
def test_legacy_poisson_lu_is_migrated_to_the_stencil(operator: Any) -> None:
    grid_r, grid_z = np.linspace(0.2, 0.9, 7), np.linspace(-0.6, 0.6, 9)
    r_plus, r_minus = poisson_stencil(grid_r, grid_z, operator)
    old = {"SIZES": {}, "GRID": {"R": grid_r, "Z": grid_z}, "POISSON": legacy_lu_bands(r_plus, r_minus, len(grid_z))}
    migrated = migrate_legacy_preshot(old)
    assert set(migrated["POISSON"]) == {"R_PLUS", "R_MINUS"}
    np.testing.assert_array_equal(migrated["POISSON"]["R_PLUS"], r_plus)
    np.testing.assert_array_equal(migrated["POISSON"]["R_MINUS"], r_minus)
    assert "LOWER_BAND" in old["POISSON"]  # Original data was not mutated.


def test_legacy_poisson_lu_of_another_operator_is_rejected() -> None:
    grid_r, grid_z = np.linspace(0.2, 0.9, 7), np.linspace(-0.6, 0.6, 9)
    r_plus, r_minus = poisson_stencil(grid_r, grid_z, "grad_shafranov")
    old = {"SIZES": {}, "GRID": {"R": grid_r, "Z": grid_z}}
    old["POISSON"] = legacy_lu_bands(r_plus * 1.001, r_minus, len(grid_z))
    with pytest.raises(PreshotError, match="rebuild the preshot"):
        migrate_legacy_preshot(old)
    old["POISSON"] = {**legacy_lu_bands(r_plus, r_minus, len(grid_z)), "R_PLUS": r_plus}
    with pytest.raises(PreshotError, match="ambiguous"):
        migrate_legacy_preshot(old)


def test_thin_reader_falls_back_to_legacy_poisson_lu(monkeypatch: pytest.MonkeyPatch) -> None:
    """A preshot without POISSON:R_PLUS, R_MINUS is read with its LU factors, each fetched once."""
    legacy = {name: np.full(3, index) for index, name in enumerate(LEGACY_POISSON_NODES)}
    requested: list[str] = []

    class TreeNNF(Exception):
        pass

    class Connection:
        def __init__(self, server: str) -> None:
            pass

        def __enter__(self) -> Connection:
            return self

        def __exit__(self, *args: object) -> None:
            pass

        def openTree(self, tree: str, pulse: int) -> None:
            pass

        def get(self, expression: str) -> SimpleNamespace:
            name = expression.split(":")[-1]
            requested.append(name)
            if name not in legacy:
                raise TreeNNF(expression)
            return SimpleNamespace(data=lambda: legacy[name])

    exceptions = SimpleNamespace(TreeNNF=TreeNNF)
    monkeypatch.setitem(sys.modules, "mdsthin", SimpleNamespace(Connection=Connection, exceptions=exceptions))
    nodes = tuple(node for node in dd.PRESHOT_NODES if node.path[1] == "POISSON" and node.path[2] != "RHS_SCALE")
    nested = read_mdsplus_nodes(52_000_230, "TEST", nodes)
    assert set(nested["PRESHOT"]["POISSON"]) == set(LEGACY_POISSON_NODES)
    assert requested == ["R_PLUS", *LEGACY_POISSON_NODES, "R_MINUS"]

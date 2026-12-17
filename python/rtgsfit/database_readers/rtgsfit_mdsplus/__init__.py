"""Read the preshot from the RTGSFIT MDSplus tree (TE network only).

Settings, `preshot/rtgsfit_mdsplus/`: `pulse` (e.g. 99_000_230), `run_name` (e.g. `PRESHOT24`) and
optionally `server` (default `smaug`). The preshot is written there by
`python -m rtgsfit preshot <settings>` with the `rtgsfit_mdsplus` writer.

`mdsthin` is imported lazily because it is only needed here.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from rtgsfit import data_dictionary as dd
from rtgsfit.database_readers import PreshotReader
from rtgsfit.preshot import LEGACY_FIT_GREENS
from rtgsfit.preshot import LEGACY_POISSON_NODES
from rtgsfit.preshot import LEGACY_PRESHOT_NAMES
from rtgsfit.preshot import LEGACY_SIGNAL_MAPPINGS
from rtgsfit.preshot import Preshot
from rtgsfit.preshot import PreshotError
from rtgsfit.settings import Settings

DEFAULT_SERVER = "smaug"


def _decode(value: Any) -> Any:
    if isinstance(value, bytes):
        return value.decode().strip()
    if isinstance(value, np.ndarray) and value.dtype.kind in "SO":
        return np.array([_decode(item) for item in value.ravel()]).reshape(value.shape)
    return value


def read_mdsplus_nodes(
    pulse: int,
    run_name: str,
    nodes: tuple[dd.Node, ...],
    server: str = DEFAULT_SERVER,
    *,
    legacy_preshot: bool = False,
) -> dict[str, Any]:
    """Read `nodes` of `\\RTGSFIT::TOP.<run_name>` into a nested dictionary.

    A preshot written before POISSON:R_PLUS, R_MINUS existed has the LU factors instead; those are
    read so that `Preshot.from_nested` can migrate them. It also migrates a missing SETTINGS:IP_SIGN.
    Return the two signal mappings under their current keys, including for earlier row-major runs.
    """
    import mdsthin

    nested: dict[str, Any] = {}
    legacy_names = {**LEGACY_PRESHOT_NAMES, **LEGACY_FIT_GREENS}
    legacy_mappings: bool | None = None
    with mdsthin.Connection(server) as connection:
        connection.openTree(dd.TREE_NAME, pulse)
        for node in nodes:
            node_path = node.path
            if legacy_preshot and node.path[0] == "PRESHOT":
                _, group, name = node.path
                if group == "INFO" and name in ("MU0", "PSI_TO_WB"):
                    continue
                node_path = ("PRESHOT", group, legacy_names.get((group, name), name))
            read_path = node_path
            if node_path[0] == "PRESHOT" and node_path[1:] in LEGACY_SIGNAL_MAPPINGS:
                _, group, name = node_path
                old = LEGACY_SIGNAL_MAPPINGS[group, name]
                members = connection.get(f'getnci("\\\\{dd.TREE_NAME}::TOP.{run_name}.PRESHOT.{group}:*", "NODE_NAME")')
                names = {str(_decode(item)).strip() for item in np.atleast_1d(members.data())}
                if (name in names) == (old in names) or legacy_mappings not in (None, old in names):
                    raise PreshotError(f"ambiguous or incomplete signal mappings in {run_name} at {group}:{name}")
                legacy_mappings = old in names
                if legacy_mappings:
                    read_path = ("PRESHOT", group, old)
            mds_path = ".".join(read_path[:-1]) + ":" + read_path[-1] if len(read_path) > 1 else read_path[0]
            path = f"\\{dd.TREE_NAME}::TOP.{run_name}.{mds_path}"
            try:
                value = connection.get(path).data()
            except mdsthin.exceptions.TreeNNF:
                if node_path == ("PRESHOT", "SETTINGS", "IP_SIGN"):
                    continue
                if node_path[:2] != ("PRESHOT", "POISSON") or node_path[2] not in ("R_PLUS", "R_MINUS"):
                    raise
                if "LOWER_BAND" in nested.get("PRESHOT", {}).get("POISSON", {}):
                    continue
                for name in LEGACY_POISSON_NODES:
                    legacy_path = f"\\{dd.TREE_NAME}::TOP.{run_name}.PRESHOT.POISSON:{name}"
                    dd.nested_set(nested, ("PRESHOT", "POISSON", name), _decode(connection.get(legacy_path).data()))
                continue
            dd.nested_set(nested, node_path, _decode(value))
    return nested


class RtgsfitMdsplusReader(PreshotReader):
    def read_preshot(self, settings: Settings) -> Preshot:
        section = settings["preshot"]["rtgsfit_mdsplus"]
        nested = read_mdsplus_nodes(
            int(section["pulse"]),
            str(section["run_name"]),
            dd.PRESHOT_NODES,
            section.get("server", DEFAULT_SERVER),
            legacy_preshot=section.get("legacy_schema", False),
        )
        return Preshot.from_nested(nested)

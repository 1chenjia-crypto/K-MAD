"""K-MAD agent sources, as used for the manuscript analyses.

Import-path compatibility
-------------------------
These modules were written against the original working-tree layout, in which
the helper packages lived under a single top-level ``tools`` package::

    tools/shared/      tools/k_tools/   tools/e_tools/
    tools/m_tools/     tools/dewr_tools/

For this release the helpers were moved next to the agent that uses them
(``kmad/agents/k_agent/k_tools/`` and so on).  The ~60 ``from tools.…`` import
statements were deliberately left untouched so the agent sources stay
byte-identical to the code that produced the reported results.

Importing ``kmad.agents`` installs a finder that resolves the historical
``tools.*`` names onto their current locations, so the original imports keep
working without editing the audited sources.
"""

import importlib
import importlib.abc
import importlib.util
import sys

# historical name -> current location
_ALIASES = {
    "tools.shared": "kmad.agents._shared.shared",
    "tools.k_tools": "kmad.agents.k_agent.k_tools",
    "tools.e_tools": "kmad.agents.e_agent.e_tools",
    "tools.m_tools": "kmad.agents.m_agent.m_tools",
    "tools.dewr_tools": "kmad.agents.dewr_agent.dewr_tools",
}


def _resolve(name):
    """Map a historical ``tools.*`` module name onto its current name."""
    if name == "tools":
        return __name__  # bare `import tools` -> this package
    for old, new in _ALIASES.items():
        if name == old:
            return new
        if name.startswith(old + "."):
            return new + name[len(old):]
    return None


class _ToolsCompatFinder(importlib.abc.MetaPathFinder):
    """Redirect ``tools.*`` imports onto the reorganized packages."""

    def find_spec(self, fullname, path=None, target=None):
        if fullname != "tools" and not fullname.startswith("tools."):
            return None
        target_name = _resolve(fullname)
        if target_name is None:
            return None
        module = importlib.import_module(target_name)
        sys.modules[fullname] = module
        spec = importlib.util.spec_from_loader(fullname, loader=None)
        spec.submodule_search_locations = getattr(module, "__path__", None)
        return spec


def _install():
    if not any(isinstance(f, _ToolsCompatFinder) for f in sys.meta_path):
        sys.meta_path.insert(0, _ToolsCompatFinder())


_install()

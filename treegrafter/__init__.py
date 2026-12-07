from importlib.metadata import PackageNotFoundError, version

from .core import Result, TreeGrafter

try:
    __version__ = version("treegrafter")
except PackageNotFoundError:
    __version__ = "unknown"

__all__ = ["Result", "TreeGrafter", "__version__"]

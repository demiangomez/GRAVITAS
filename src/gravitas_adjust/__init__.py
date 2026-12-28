"""GRAVITAS: adjustment of relative gravity lines into a gravity network."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("gravitas-adjust")  # from the tag of the repository, when the package is built
except PackageNotFoundError:
    __version__ = "source code"  # used from the folder, not installed

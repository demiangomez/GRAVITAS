"""Start of the program: gravitas, or gravitas FOLDER to open a project."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path


HELP = """gravitas                    open the program
gravitas FOLDER             open the program with a project
gravitas --example FOLDER   make a folder with the files of the example network
gravitas --version          show the version"""


def copy_example(folder) -> int:
    folder = Path(folder)
    if folder.exists():
        print(f"{folder} already exists. Choose another name; nothing was written.")
        return 1
    shutil.copytree(Path(__file__).parent / "data" / "example", folder)
    print(f"The example network was written in {folder.resolve()}")
    return 0


def make_application():
    """Qt application with the fonts of the program."""
    import matplotlib

    matplotlib.use("QtAgg")
    from PySide6.QtWidgets import QApplication

    from .gui import theme
    from .gui.common import FONTS, show_unexpected_error

    matplotlib.rcParams.update({"font.family": "sans-serif", "font.sans-serif": FONTS, "font.size": 11})
    application = QApplication.instance() or QApplication(sys.argv[:1])
    application.setApplicationName("GRAVITAS")
    theme.apply(application)
    sys.excepthook = show_unexpected_error
    return application


def main() -> int:
    from . import __version__

    arguments = sys.argv[1:]
    if arguments and arguments[0] in ("--version", "-V"):
        print(f"GRAVITAS {__version__}")
        return 0
    if arguments and arguments[0] in ("--help", "-h"):
        print(HELP)
        return 0
    if arguments and arguments[0] == "--example":
        return copy_example(arguments[1] if len(arguments) > 1 else "gravitas_example")
    application = make_application()
    from .gui.main_window import MainWindow
    from .io.session_log import log

    log.start(__version__)
    application.aboutToQuit.connect(log.finish)

    window = MainWindow()
    window.show()
    if arguments:
        window.open_folder(arguments[0])
    return application.exec()


if __name__ == "__main__":
    sys.exit(main())

"""Start of the program: gravitas, or gravitas FOLDER to open a project."""

from __future__ import annotations

import sys


def make_application():
    """Qt application with the fonts of the program."""
    import matplotlib

    matplotlib.use("QtAgg")
    from PySide6.QtGui import QFont
    from PySide6.QtWidgets import QApplication

    from .gui.common import FONTS, show_unexpected_error

    matplotlib.rcParams.update({"font.family": "sans-serif", "font.sans-serif": FONTS, "font.size": 11})
    application = QApplication.instance() or QApplication(sys.argv[:1])
    application.setApplicationName("GRAVITAS")
    font = QFont(FONTS)
    font.setPointSize(max(application.font().pointSize(), 10))
    application.setFont(font)
    sys.excepthook = show_unexpected_error
    return application


def main() -> int:
    from . import __version__

    arguments = sys.argv[1:]
    if arguments and arguments[0] in ("--version", "-V"):
        print(f"GRAVITAS {__version__}")
        return 0
    if arguments and arguments[0] in ("--help", "-h"):
        print("gravitas            open the program\ngravitas FOLDER     open the program with a project")
        return 0
    application = make_application()
    from .gui.main_window import MainWindow

    window = MainWindow()
    window.show()
    if arguments:
        window.open_folder(arguments[0])
    return application.exec()


if __name__ == "__main__":
    sys.exit(main())

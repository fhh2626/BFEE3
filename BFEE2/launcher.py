"""Shared GUI entry point for BFEE2Gui.py and BFEE3Gui.py."""

import sys

from PySide6.QtWidgets import QApplication

from BFEE2 import gui


def main():
    app = QApplication(sys.argv)
    # Keep the main window alive until the event loop exits.
    window = gui.mainUI()
    return app.exec()

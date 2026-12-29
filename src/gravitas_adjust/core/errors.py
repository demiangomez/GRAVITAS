"""Error with a message written for the user of the program."""


class GravitasError(Exception):
    """A problem that the user can correct. code identifies it in the tests; the text is shown in a window."""

    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code
        self.message = message

"""The one exception of the tool: a run is refused, with a code from the closed list and the values found. MIT licence."""


class Refusal(Exception):
    """Raised when a run cannot be carried out. `code` is a key of rules.CODES, `detail` holds the values found."""

    def __init__(self, code, **detail):
        super().__init__(code)
        self.code = code
        self.detail = detail
        self.report = None     # the report of the refused run, set by the entry points

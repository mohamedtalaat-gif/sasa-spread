"""The hash of the rules and the way a report is written. A report holds no date, no machine and no path. MIT licence."""
import hashlib
import json

from . import rules
from .radii import TABLES, Table


def canonical(obj):
    """The report as bytes that are the same for the same content: sorted keys, no spaces, ASCII."""
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')


def rules_description():
    """Everything that decides a number apart from the input, the options and the radius table of the run."""
    return {
        'quantity': rules.QUANTITY, 'defaults': rules.DEFAULTS, 'bounds': {k: list(v) for k, v in rules.BOUNDS.items()},
        'limits': rules.LIMITS, 'min_distance': rules.MIN_DISTANCE, 'waters': list(rules.WATERS),
        'hydrogen': list(rules.HYDROGEN), 'point_set': rules.POINT_SET, 'rotation_law': rules.ROTATION_LAW,
        'sum_rule': rules.SUM_RULE, 'codes': rules.CODES, 'not_done': rules.NOT_DONE,
        'tables': {name: Table(name).sha256() for name in sorted(TABLES)},
    }


def rules_sha256():
    return hashlib.sha256(canonical(rules_description())).hexdigest()

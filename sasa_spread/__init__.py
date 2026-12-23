"""sasa-spread: solvent-accessible surface area with a stated sampling spread, or exact, from a named and hashed radius table. MIT licence."""
from .api import VERSION, analyze, compute, compute_file
from .errors import Refusal
from .radii import TABLES, Table
from .report import canonical, rules_sha256

__version__ = VERSION
__all__ = ['Refusal', 'TABLES', 'Table', 'VERSION', 'analyze', 'canonical', 'compute', 'compute_file', 'rules_sha256']

# Partial type stub for astropy.constants. The constants (such as c and h)
# are created at import time from the active CODATA and IAU versions, so type
# checkers cannot see them in the source. This stub makes any attribute of
# astropy.constants resolve to a Constant. Submodules of astropy.constants
# are not affected, because py.typed in astropy-stubs marks this stub package
# as partial (PEP 561).

from astropy.constants.constant import Constant as Constant
from astropy.constants.constant import EMConstant as EMConstant

def __getattr__(name: str) -> Constant: ...

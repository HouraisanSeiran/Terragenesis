"""Compatibility entry for the R12 uncapped river-valley experiment."""

from .pyramid_lake_valleys import AREA_BANDS_KM2, REFERENCE_REGIONS, _widen_valleys
from .pyramid_lake_valleys import reference_table as _reference_table

VERSION = 'river-valley-reference-bands-1'


def reference_table(document):
    return _reference_table(document, include_depth=False)


def widen_valleys(bed_m, land, receiver, order, area_m2, mean_q_m3_s,
                  mountain, plateau, spacing_m, table, *, mode):
    return _widen_valleys(bed_m, land, receiver, order, area_m2, mean_q_m3_s,
                         mountain, plateau, spacing_m, table, mode=mode,
                         legacy_version=VERSION)

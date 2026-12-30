"""Aggregate independent occupancy measurements in replica order."""

import numpy as np
from dta.Site import Site, SiteOccupancy, _OccupancyStatistics
from dta.SymmetricSite import SymmetricSite
from dta.density import DensityResult


class SiteAcrossReplicas(_OccupancyStatistics):
    """Measure the same region for each replica.

    Supply a list of frame-resolved density results or count arrays, a Site
    or SymmetricSite, and the temperature in kelvin for affinity calculations.
    Histograms pool all observations. dG_std uses one affinity per replica,
    keeping symmetric subunits within their respective replicas.
    """

    def __init__(self, replica_list: list[DensityResult | np.ndarray],
                 base_site: Site | SymmetricSite, *, temperature: float | None = None):
        if isinstance(base_site, Site):
            if base_site.bin_coords is None:
                raise ValueError("The base_site needs to be fully defined before creating a Site_Across_Replicas.")
        elif not isinstance(base_site, SymmetricSite):
            raise ValueError("base_site must be a Site or SymmetricSite")
        if not isinstance(replica_list, list):
            raise TypeError("replica_list must be a list.")
        if not replica_list:
            raise ValueError("replica_list cannot be empty.")
        super().__init__(temperature)
        self.name = base_site.name
        self.grid = base_site.grid
        self.base_site = base_site.copy(base_site.name)
        self._occupancies = tuple(
            SiteOccupancy(base_site.copy(f"{base_site.name}_rep{index}"), result, temperature=temperature)
            for index, result in enumerate(replica_list, start=1)
        )

    def __iter__(self):
        """Yield one occupancy per replica in input order."""
        yield from self.occupancies

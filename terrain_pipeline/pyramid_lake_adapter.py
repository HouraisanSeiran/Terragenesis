"""Optional P5 adapter to the existing certified TG lake annual water model."""

from pathlib import Path

import numpy as np


def actual_water_year(geometry, land, water_directory, output_directory):
    """Consume actual saved snow/liquid and PET; never infer liquid from P/PET.

    This adapter retains the original module's empty-initial-stock, monthly
    operator split and mass-account checks. It does not infer per-pool salt flux
    from the annual domain total; salt needs certified actual per-pool budgets.
    """
    from terrain_pipeline.world_lake_year import compute_year, PARAMETERS

    directory, output = Path(water_directory), Path(output_directory)
    output.mkdir(parents=True, exist_ok=False)
    liquid = np.load(directory / 'monthly_liquid_input_mm.npy', mmap_mode='r')
    pet = np.load(directory / 'monthly_pet_mm.npy', mmap_mode='r')
    parameters = {name: np.load(directory / (name + '.npy'), mmap_mode='r') for name in PARAMETERS}

    def sink(month, arrays):
        for name, value in arrays.items():
            np.save(output / f'{month:02d}-{name}.npy', value)

    return compute_year(geometry, liquid, pet, parameters, land,
                        max_cells=land.size, output_sink=sink)

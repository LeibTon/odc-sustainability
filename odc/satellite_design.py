"""Size of a data center satellite.

Paper: Methodology, "Satellite Designs" (equations after Turyshev 2026).

    total power      P_tot = overhead * P_IT
    solar array      A_pv  = P_tot / (eta_m q_pv) * [1 + (1-f)/(f eta_b)] / f_EOL
    radiator         A_r   = P_tot / (emissivity view sigma_SB T^4 - q_e)
    cross-section    sigma = (A_pv + A_r) / 2     (randomly turned flat plates)
"""
from dataclasses import dataclass

import numpy as np

from . import parameters as P


@dataclass(frozen=True)
class Satellite:
    name: str
    array_area_m2: float
    radiator_area_m2: float
    mass_kg: float

    @property
    def panel_area_m2(self):
        return self.array_area_m2 + self.radiator_area_m2

    @property
    def cross_section_m2(self):
        return 0.5 * self.panel_area_m2

    @property
    def area_to_mass(self):
        return self.cross_section_m2 / self.mass_kg

    @property
    def radius_km(self):
        return float(radius_km(self.cross_section_m2))


def radius_km(cross_section_m2):
    """Radius of the circle with the same area."""
    return np.sqrt(np.asarray(cross_section_m2) / np.pi) / 1000


def panel_areas(compute_power_kw=P.COMPUTE_POWER_KW, **changed_inputs):
    """Solar array and radiator area (m^2)."""
    inputs = {**P.SIZING_INPUTS, **changed_inputs}
    total_power_w = inputs["power_overhead"] * compute_power_kw * 1000
    sunlit = inputs["sunlit_fraction"]
    shadow_factor = 1 + (1 - sunlit) / (sunlit * inputs["battery_efficiency"])
    array_area = (total_power_w
                  / (inputs["power_management_efficiency"] * inputs["array_output_w_per_m2"])
                  * shadow_factor / inputs["end_of_life_power_ratio"])
    net_heat_rejected = (inputs["radiator_emissivity"] * inputs["radiator_view_factor"]
                         * P.STEFAN_BOLTZMANN * inputs["radiator_temperature_k"]**4
                         - inputs["absorbed_heat_w_per_m2"])
    return array_area, total_power_w / net_heat_rejected


def data_center_designs():
    """Design study: the calculated area at the two published masses."""
    array_area, radiator_area = panel_areas()
    return [Satellite("heavy data center", array_area, radiator_area, P.HEAVY_MASS_KG),
            Satellite("light data center", array_area, radiator_area, P.LIGHT_MASS_KG)]


def area_study_satellites():
    """Area study: same mass, communications area against data center area."""
    data_center_area = data_center_designs()[0].panel_area_m2
    return [Satellite("communications", P.COMMS_PANEL_AREA_M2, 0.0, P.COMMS_MASS_KG),
            Satellite("data center", data_center_area, 0.0, P.COMMS_MASS_KG)]


def communications_satellite():
    return area_study_satellites()[0]

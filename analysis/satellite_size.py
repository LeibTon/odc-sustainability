"""Results, "What Has Been Disclosed": size of the modelled satellites."""
from odc import satellite_design


def run():
    satellites = (satellite_design.data_center_designs()
                  + [satellite_design.communications_satellite()])
    return {s.name: dict(array_area_m2=s.array_area_m2,
                         radiator_area_m2=s.radiator_area_m2,
                         mass_kg=s.mass_kg,
                         cross_section_m2=s.cross_section_m2,
                         area_to_mass=s.area_to_mass)
            for s in satellites}

import numpy as np
import math

class LaminatePressureAnalysis:

    def __init__(self, laminate):
        self.laminate = laminate

    def calculate_laminate_pressure_stresses_and_loads(self):

        # Calculate the hoop stress based on the outer diameter.
        hoop_stress = (self.laminate.analysis_parameters["pressure_vessel_internal_pressure_mpa"] * self.laminate.analysis_parameters["pressure_vessel_outer_diameter_mm"]) / (2 * self.laminate.analysis_parameters["pressure_vessel_wall_thickness_mm"])

        # Calculate the longitudinal stress based on the outer diameter. This is also the stress within the end caps of the pressure vessel, assuming they are hemispherical.
        longitudinal_stress = hoop_stress / 2

        # Assembly the stresses into a 1x3 matrix, for Sx, Sy, and Sxy, then calculate the loads by multiplying by the wall thickness.
        self.laminate.laminate_data["laminate_pressure_stress_laminate_coordinate_system_mpa"] = np.array([[hoop_stress], [longitudinal_stress], [0]])
        self.laminate.laminate_data["laminate_pressure_load_laminate_coordinate_system_n_per_mm"] = self.laminate.laminate_data["laminate_pressure_stress_laminate_coordinate_system_mpa"] * self.laminate.analysis_parameters["pressure_vessel_wall_thickness_mm"]

        if self.laminate.print_output:
            self.laminate.print_header("Stresses and Loads in the Laminate Coordinate System due to Internal Pressure:")
            self.laminate.display_matrix(self.laminate.laminate_data["laminate_pressure_stress_laminate_coordinate_system_mpa"], header="Pressure Stress:", unit="MPa", var_name=f"\sigma^P_{{xyz}}")
            self.laminate.display_matrix(self.laminate.laminate_data["laminate_pressure_load_laminate_coordinate_system_n_per_mm"], header="Pressure Load:", unit="N mm^{-1}", after=True, var_name=f"\\mathbf{{N}}^P_{{xyz}}")

        return self
    
    def combine_pressure_and_thermal_loads(self):

        # Calculate the total load for the laminate by combining the pressure loads with the thermal loads.
        self.laminate.laminate_data["laminate_total_extensional_load_n_per_mm"] = self.laminate.laminate_data["laminate_pressure_load_laminate_coordinate_system_n_per_mm"] + self.laminate.laminate_data["thermal_load_extensional_laminate"]

        if self.laminate.print_output:
            self.laminate.print_header("Combined Loading for Laminate Due to Internal Pressure and Thermal Effects:")
            self.laminate.display_matrix(self.laminate.laminate_data["laminate_total_extensional_load_n_per_mm"], header="Total Loading for Laminate:", var_name="\mathbf{{N}}_{xyz}", after=True, scientific=False, unit="N\, mm^{-1}")

        return self
    
    def calculate_total_common_strain(self):

        # Calculate the total common strain for the laminate by multiplying the common strain by the inverse A matrix
        self.laminate.laminate_data["total_common_strain_laminate"] = (self.laminate.laminate_data["a_matrix_inverse"] @ self.laminate.laminate_data["laminate_total_extensional_load_n_per_mm"]).round(10) + 0

        if self.laminate.print_output:
            self.laminate.print_header("Total Strain for the Overall Laminate:")
            self.laminate.display_matrix(self.laminate.laminate_data["total_common_strain_laminate"], header="Total Common Strain for the Laminate:", var_name="\epsilon^0", after=True, scientific=True)

        return self
    
    def calculate_total_strain_for_each_ply_laminate_coordinate_system(self):

        # Calculate the total extensional strain for each ply in the laminate in the laminate coordinate system.
        self.laminate.ply_data["final_strain_laminate_coordinate_system"] = self.laminate.ply_data.apply(lambda row: self.laminate.laminate_data["total_common_strain_laminate"] - row["thermal_strain_laminate_coordinate_system"], axis=1)

        if self.laminate.print_output:
            self.laminate.print_header("Total Ply Strain in the Laminate Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, "final_strain_laminate_coordinate_system", header="", var_name="(\epsilon_{{xyz}})", after=True, scientific=True)

        return self

    def calculate_total_strain_for_each_ply_material_coordinate_system(self):

        # Convert the total strains to the material coordinate system for each ply.
        self.laminate.ply_data["final_strain_material_coordinate_system"] = self.laminate.ply_data.apply(lambda row: row["transformation_matrix"] @ row["final_strain_laminate_coordinate_system"], axis=1)
        
        if self.laminate.print_output:
            self.laminate.print_header("Final Strain in the Material Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, "final_strain_material_coordinate_system", header="", var_name="(\epsilon_{{123}})", after=True, scientific=True, unit="")

        return self

    def calculate_final_stresses_for_each_ply_material_coordinate_system(self):

        # Calculate the stresses in each ply by multiplying by the stiffness matrix.
        self.laminate.ply_data["total_stress_material_coordinate_system_mpa"] = self.laminate.ply_data.apply(lambda row: (self.laminate.ply_stiffness_matrix_material_coordinate_system @ row["final_strain_laminate_coordinate_system"]), axis=1)

        if self.laminate.print_output:
            self.laminate.print_header("Final Stress in the Material Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, "total_stress_material_coordinate_system_mpa", header="", var_name=f"(\sigma^R_{{123}})", unit="MPa", after=True)

        return self
    
    def initialise_failure_columns(self):

        # Initialise the dataframe columns required to perform the failure analysis.
        self.laminate.ply_data["final_strain_laminate_coordinate_system"] = 0.0
        self.laminate.ply_data["final_strain_material_coordinate_system"] = 0.0
        self.laminate.ply_data["total_stress_material_coordinate_system_mpa"] = 0.0
        self.laminate.ply_data["hashin_fibre_check"] = 0.0
        self.laminate.ply_data["hashin_matrix_check"] = 0.0
        self.laminate.ply_data["tsai_hill_check"] = 0.0
        self.laminate.ply_data["hashin_fibre_failure"] = False
        self.laminate.ply_data["hashin_matrix_failure"] = False
        self.laminate.ply_data["tsai_hill_failure"] = False
        self.laminate.ply_data["ply_failed"] = False
        self.laminate.ply_data["ply_failure_criterion"] = ""
        self.laminate.ply_data["ply_failure_pressure"] = 0.0

        return self

    def check_hashin_failure_criterion(self):

        x_t = self.laminate.material_properties["tensile_strength_fibre_direction_mpa"]
        y_t = self.laminate.material_properties["tensile_strength_transverse_direction_mpa"]
        x_c = self.laminate.material_properties["compressive_strength_fibre_direction_mpa"]
        y_c = self.laminate.material_properties["compressive_strength_transverse_direction_mpa"]
        s = self.laminate.material_properties["shear_strength_mpa"]

        # Calculate the fibre failure for a tensile stress in the x direction.
        self.ply_data_unfailed.loc[self.s11 > 0, "hashin_fibre_check"] = (self.s11/x_t)**2 + (self.s12/s)**2

        # Calculate the fibre failure for a compressive stress in the x direction.
        self.ply_data_unfailed.loc[self.s11 <= 0, "hashin_fibre_check"] = (self.s11/x_c)**2

        # Calculate the matrix failure for a tensile stress in the y direction.
        self.ply_data_unfailed.loc[self.s22 >= 0, "hashin_matrix_check"] = (self.s22/y_t)**2 + (self.s12/s)**2

        # Calculate the matrix failure for a compressive stress in the y direction.
        self.ply_data_unfailed.loc[self.s22 < 0, "hashin_matrix_check"] = (self.s22/y_c)**2 + (self.s12/s)
 
        # For plies that have exceeded 1 for the failure criteria, set them to failed.
        self.ply_data_unfailed.loc[(self.ply_data_unfailed["hashin_fibre_check"] >= 1), ["hashin_fibre_failure", "ply_failed", "ply_failure_pressure"]] = [True, True, self.laminate.analysis_parameters["pressure_vessel_internal_pressure_mpa"]]
        self.ply_data_unfailed.loc[(self.ply_data_unfailed["hashin_matrix_check"] >= 1), ["hashin_matrix_failure", "ply_failed", "ply_failure_pressure"]] = [True, True, self.laminate.analysis_parameters["pressure_vessel_internal_pressure_mpa"]]

        self.laminate.ply_data.loc[self.failure_criteria] = self.ply_data_unfailed

        return self
    
    def check_tsai_hill_failure_criterion(self):

        s = self.laminate.material_properties["shear_strength_mpa"]

        # Calculate Tsai-Hill criterion for a tensile x and tensile y stress
        self.ply_data_unfailed.loc[
            ((self.s11 >= 0) &
            (self.s22 >= 0)), "tsai_hill_check"] = (self.s11**2/self.laminate.material_properties["tensile_strength_fibre_direction_mpa"]**2) \
                - ((self.s11*self.s22)/self.laminate.material_properties["tensile_strength_fibre_direction_mpa"]**2) \
                + (self.s22**2/self.laminate.material_properties["tensile_strength_transverse_direction_mpa"]**2) \
                + (self.s12**2/s**2)
        
        # Calculate Tsai-Hill criterion for a tensile x and compressive y stress
        self.ply_data_unfailed.loc[
            ((self.s11 >= 0) &
            (self.s22 < 0)), "tsai_hill_check"] = (self.s11**2/self.laminate.material_properties["tensile_strength_fibre_direction_mpa"]**2) \
                - ((self.s11*self.s22)/self.laminate.material_properties["tensile_strength_fibre_direction_mpa"]**2) \
                + (self.s22**2/self.laminate.material_properties["compressive_strength_transverse_direction_mpa"]**2) \
                + (self.s12**2/s**2)

        # Calculate Tsai-Hill criterion for a compressive x and tensile y stress
        self.ply_data_unfailed.loc[
            ((self.s11 < 0) &
            (self.s22 >= 0)), "tsai_hill_check"] = (self.s11**2/self.laminate.material_properties["compressive_strength_fibre_direction_mpa"]**2) \
                - ((self.s11*self.s22)/self.laminate.material_properties["compressive_strength_fibre_direction_mpa"]**2) \
                + (self.s22**2/self.laminate.material_properties["tensile_strength_transverse_direction_mpa"]**2) \
                + (self.s12**2/s**2)

        # Calculate Tsai-Hill criterion for a compressive x and compressive y stress
        self.ply_data_unfailed.loc[
            ((self.s11 < 0) &
            (self.s22 < 0)), "tsai_hill_check"] = (self.s11**2/self.laminate.material_properties["compressive_strength_fibre_direction_mpa"]**2) \
                - ((self.s11*self.s22)/self.laminate.material_properties["compressive_strength_fibre_direction_mpa"]**2) \
                + (self.s22**2/self.laminate.material_properties["compressive_strength_transverse_direction_mpa"]**2) \
                + (self.s12**2/s**2)
        
        # For plies that have exceeded 1 for the failure criterion, set them to failed.
        self.ply_data_unfailed.loc[(self.ply_data_unfailed["tsai_hill_check"] >= 1), ["tsai_hill_failure", "ply_failed", "ply_failure_pressure"]] = [True, True, self.laminate.analysis_parameters["pressure_vessel_internal_pressure_mpa"]]
        self.laminate.ply_data.loc[self.failure_criteria] = self.ply_data_unfailed
        
        return self
    
    def check_ply_failure(self, hashin=True, tsai_hill=True):

        self.failure_criteria = (self.laminate.ply_data["ply_failed"] == False)
        self.ply_data_unfailed = self.laminate.ply_data.loc[self.failure_criteria].copy()

        self.s11 = self.ply_data_unfailed["total_stress_material_coordinate_system_mpa"].apply(lambda x: x[0][0])
        self.s22 = self.ply_data_unfailed["total_stress_material_coordinate_system_mpa"].apply(lambda x: x[1][0])
        self.s12 = self.ply_data_unfailed["total_stress_material_coordinate_system_mpa"].apply(lambda x: x[2][0])

        if hashin:
            self.check_hashin_failure_criterion()
        if tsai_hill:
            self.check_tsai_hill_failure_criterion()

        # If all plies have failed, then set the overall composite failure state to failed.
        if len(self.laminate.ply_data.loc[self.failure_criteria]) == 0:
            self.laminate.composite_failed = True

        self.laminate.ply_data["ply_failure_criterion"] = self.laminate.ply_data[["hashin_fibre_check", "hashin_matrix_check", "tsai_hill_check"]].idxmax(axis=1)

        return self
    
    def report_ply_failures(self):

        self.laminate.print_header("Laminate Failure Results:")
        self.laminate.print_result("Internal Pressure at First Ply Failure:", round(self.laminate.first_ply_failure_stress_mpa, 2), units="MPa", places=2)
        self.laminate.print_result("Internal Pressure at Final Ply Failure:", round(self.laminate.final_ply_failure_stress_mpa, 2), units="MPa", places=2)
        self.laminate.print_header()

        # Get a list of the unique failure pressures within the laminate (i.e. how many stages the laminate has failed in).
        failure_pressures = sorted([round(pressure, 2) for pressure in self.laminate.ply_data["ply_failure_pressure"].unique()])

        failure_counter = 1
        for f in failure_pressures:

            # For each failure pressure, get a list of the plies that failed at that pressure.
            failed_plies = sorted(list(self.laminate.ply_data.loc[
                self.laminate.ply_data["ply_failure_pressure"].apply(
                    lambda x: math.isclose(x, f, rel_tol=self.laminate.analysis_parameters["numerical_tolerance"])
                )
            ]["ply_number"]))
            failed_plies_string = ",".join(map(str, failed_plies))

            # For each failure pressure, get the failure criterion that was critical for those plies.
            failure_criterion = self.laminate.ply_data.loc[
                self.laminate.ply_data["ply_failure_pressure"].apply(
                    lambda x: math.isclose(x, f, rel_tol=self.laminate.analysis_parameters["numerical_tolerance"])
                )
            ]["ply_failure_criterion"].iloc[0]

            print(f"Ply Failure Stage {failure_counter}")
            self.laminate.print_result("Plies Failed:", failed_plies_string, places=0)
            self.laminate.print_result("Internal Pressure at Ply Failure:", round(f, 2), units="MPa", places=2)
            self.laminate.print_result("Critical Failure Criterion for Plies:", failure_criterion, units="", places=2) 
            self.laminate.print_header()
            failure_counter += 1

        return self


import numpy as np

class LaminateThermalAnalysis:
    '''
    This class contains the methods necessary to perform a thermal analysis of a composite laminate.
    '''

    def __init__(self, laminate):
        self.laminate = laminate

    def calculate_coefficients_of_thermal_expansion(self):
        # This function calculates the coefficients of thermal expansion for each ply in the longitudinal and transverse directions,
        # using the properties of the fibre and matrix. The delta between curing temperature and room temperature is also calculated.

        # Counter variable to count the number of digits in the student number.
        student_number_digits = 0

        # For each digit in the student number:
        for digit in str(self.laminate.analysis_parameters["student_number"]):
            # Append that digit to the running total of the sum of the digits.
            student_number_digits += int(digit)

        # Define the curing temperature of the laminate based on the sum of digits in the student number.
        self.laminate.analysis_parameters["curing_temperature_c"] = 150 + (2 * student_number_digits)

        # Calculate the difference in temperature between the curing temperature and room temperature.
        self.laminate.analysis_parameters["delta_t_c"] = self.laminate.analysis_parameters["room_temperature_c"] - self.laminate.analysis_parameters["curing_temperature_c"]

        # Assign material properties from the "material_properties" dictionary to individual variables to improve formula readability.
        a_f = self.laminate.material_properties["coeff_thermal_expansion_fibre_per_k"]
        a_m = self.laminate.material_properties["coeff_thermal_expansion_matrix_per_k"]
        e_f = self.laminate.material_properties["elastic_modulus_fibre_mpa"]
        e_m = self.laminate.material_properties["elastic_modulus_matrix_mpa"]
        v_f = self.laminate.material_properties["volume_fraction_fibre"]
        v_m = self.laminate.material_properties["volume_fraction_matrix"]
        nu_f = self.laminate.material_properties["poissons_ratio_fibre"]
        nu_m = self.laminate.material_properties["poissons_ratio_matrix"]

        # First determine the coefficient of thermal expansion in the fibre direction, using Equation 4.46 from Ref. [3] (Page 123).
        # Isotropy of the fibres is assumed, and therefore the properties in the axial direction can be replaced by the properties of the fibres.
        a_1 = (a_f*v_f*e_f + a_m*v_m*e_m) / (v_f*e_f + v_m*e_m)

        # Calculate the coefficient of thermal expanision in the transverse directions, using Equation 4.47 from Ref. [3] (Page 123).
        a_2 = (1+nu_f)*a_f*v_f + (1+nu_m)*a_m*v_m - a_1*(nu_f*v_f + nu_m*v_m)

        # Assign the newly calculated material properties into the "material_properties" dictionary.
        self.laminate.material_properties["coeff_thermal_expansion_longitudinal_direction_per_k"] = a_1
        self.laminate.material_properties["coeff_thermal_expansion_transverse_direction_per_k"] = a_2

        if self.laminate.print_output == True:
            # Print results for the curing temperature calculations.
            self.laminate.print_header("Calculation of Temperatures for the Analysis:")
            self.laminate.print_result("Student Number:", self.laminate.analysis_parameters["student_number"], 0)
            self.laminate.print_result("Sum of Student Number Digits:", student_number_digits, 0)
            self.laminate.print_result("Laminate Curing Temperature:", self.laminate.analysis_parameters["curing_temperature_c"], 0, f"{self.laminate.degrees}C")
            self.laminate.print_result("Room Temperature:", self.laminate.analysis_parameters["room_temperature_c"], 0, f"{self.laminate.degrees}C")
            self.laminate.print_result("Change in Temperature (Delta T):", self.laminate.analysis_parameters["delta_t_c"], 0, f"{self.laminate.degrees}C")

            # Print results for the coefficients of thermal expansion.
            self.laminate.print_header("Coefficients of Thermal Expansion for Each Ply:")
            self.laminate.print_result("Coefficient of Thermal Expansion (Longitudinal):", a_1, 3, "K^-1", scientific=True)
            self.laminate.print_result("Coefficient of Thermal Expansion (Transverse):", a_2, 3, "K^-1", scientific=True)
            self.laminate.print_header()

        return self
    
    def calculate_free_thermal_strains_for_all_plies_material_coordinate_system(self):

        # Calculate the thermal strains in the longitudinal and transverse directions using Equation 7.11 from Ref. [1] (Page 81).
        thermal_strain_longitudinal_direction = self.laminate.material_properties["coeff_thermal_expansion_longitudinal_direction_per_k"] * self.laminate.analysis_parameters["delta_t_c"]
        thermal_strain_transverse_direction = self.laminate.material_properties["coeff_thermal_expansion_transverse_direction_per_k"] * self.laminate.analysis_parameters["delta_t_c"]

        # Thermal shear strain equals zero in the ply coordinate system due to assumed isotropy of the fibre and matrix.
        thermal_strain_shear = 0

        # Assemble the thermal strains into a thermal strain tensor for the principal material directions.
        self.laminate.ply_free_thermal_strain_material_coordinate_system = np.array([
            [   thermal_strain_longitudinal_direction ],
            [     thermal_strain_transverse_direction ],
            [                    thermal_strain_shear ]
        ])

        if self.laminate.print_output == True:
            self.laminate.print_header("Free Thermal Strain for Each Ply in the Material Coordinate System:")
            self.laminate.display_matrix(self.laminate.ply_free_thermal_strain_material_coordinate_system, var_name="\epsilon^t_{{123}}", scientific=True)

        return self
    
    def calculate_free_thermal_strains_for_each_ply_laminate_coordinate_system(self):

        # Initialise an empty dictionary to hold the transformation matrices temporarily.
        ply_angle_data = {}

        if self.laminate.print_output == True:
            self.laminate.print_header(f"Free Thermal Strains for Each Ply Orientation in the Laminate Coordinate System:")

        # For each ply orientation within the stack:
        for angle in self.laminate.ply_angles:

            t_inv = self.laminate.ply_data.loc[self.laminate.ply_data["ply_orientation_degrees"] == angle, "transformation_matrix_inverse"].iloc[0]

            ply_strain_thermal_laminate_coordinate_system = t_inv @  self.laminate.ply_free_thermal_strain_material_coordinate_system

            # Initialise an empty dictionary to hold the transformation matrices for that orientation.
            ply_angle_data[angle] = {}
        
            # Save these matrices into the storage dictionary for that specific ply orientation.
            ply_angle_data[angle]["thermal_strain_laminate_coordinate_system"] = ply_strain_thermal_laminate_coordinate_system

            if self.laminate.print_output == True:
                self.laminate.display_matrix(ply_strain_thermal_laminate_coordinate_system, header=f"{angle}{self.laminate.degrees} Ply Orientation:", var_name=f"(\epsilon^t_{{xyz}})_{{{angle}}}", before=False, after=False, decimals=2, scientific=True)
        
        if self.laminate.print_output == True:
            self.laminate.print_header()

        # Go through the plies DataFrame, and assign the correct transformation matrix to each ply, based on its orientation.
        self.laminate.ply_data["thermal_strain_laminate_coordinate_system"] = self.laminate.ply_data["ply_orientation_degrees"].map(lambda x: ply_angle_data.get(x, {}).get("thermal_strain_laminate_coordinate_system", x))

        return self
    
    def calculate_free_thermal_load_for_each_ply_laminate_coordinate_system(self):

        # Calculate the extensional load due to the free thermal strains for each ply.
        self.laminate.ply_data["thermal_load_extensional_n"] = self.laminate.ply_data.apply(lambda row: (row["stiffness_matrix_laminate_coordinate_system"] @ row["thermal_strain_laminate_coordinate_system"]) * row["ply_thickness_mm"], axis=1)

        # Calculate the bending load due to the free thermal strains for each ply.
        self.laminate.ply_data["thermal_load_bending_n"] = self.laminate.ply_data.apply(lambda row: row["stiffness_matrix_laminate_coordinate_system"] @ row["thermal_strain_laminate_coordinate_system"] * row["distance_to_mid_surface_mm"] * row["ply_thickness_mm"], axis=1)

        if self.laminate.print_output == True:
            self.laminate.print_header(f"Thermal Loads Due to Free Thermal Strains for Each Ply in the Laminate Coordinate System:")

        if self.laminate.print_output == True:
            for index, row in self.laminate.ply_data.iterrows():
                self.laminate.display_matrix(row["thermal_load_extensional_n"], header="", var_name=f"(\mathbf{{M}}^T_{{xyz}})_{row['ply_number']}", unit="N mm^{-1}", decimals=1)
                self.laminate.display_matrix(row["thermal_load_bending_n"], header="", var_name=f"(\mathbf{{N}}^T_{{xyz}})_{row['ply_number']}", unit="N", decimals=1, after=True)

        return self
    
    def calculate_free_thermal_load_for_laminate(self):

        self.laminate.laminate_data["thermal_load_extensional_laminate"] = self.laminate.ply_data["thermal_load_extensional_n"].sum()
        self.laminate.laminate_data["thermal_load_bending_laminate"] = self.laminate.ply_data["thermal_load_bending_n"].sum()

        if self.laminate.print_output == True:
            self.laminate.print_header("Thermal Load for Laminate:")
            self.laminate.display_matrix(self.laminate.laminate_data["thermal_load_extensional_laminate"], header="Thermal Extensional Load for the Laminate:", var_name="\mathbf{{N}}^T_{xyz}", unit="N mm^{-1}", after=True)
            self.laminate.display_matrix(abs(np.round(self.laminate.laminate_data["thermal_load_bending_laminate"], 3)), header="Thermal Bending Load for the Laminate:", var_name="\mathbf{{M}}^T_{xyz}", unit="N mm^{-1}", after=True)

        return self
    
    def calculate_common_thermal_strain_for_laminate(self):

        self.laminate.laminate_data["common_thermal_strain_laminate"] = (self.laminate.laminate_data["a_matrix_inverse"] @ self.laminate.laminate_data["thermal_load_extensional_laminate"]).round(10) + 0
        self.laminate.laminate_data["common_thermal_curvature_laminate"] = (self.laminate.laminate_data["d_matrix_inverse"] @ self.laminate.laminate_data["thermal_load_bending_laminate"]).round(10) + 0

        if self.laminate.print_output == True:
            self.laminate.print_header("Common Strain and Curvature for the Overall Laminate:")
            self.laminate.display_matrix(self.laminate.laminate_data["common_thermal_strain_laminate"], header="Common Strain for the Laminate:", var_name="\epsilon^0_{{xyz}}", after=True, scientific=True)
            self.laminate.display_matrix(self.laminate.laminate_data["common_thermal_curvature_laminate"], header="Curvature for the Laminate:", var_name="\kappa_{{xyz}}", after=True)
    
    def calculate_residual_strains_for_each_ply_laminate_coordinate_system(self, restrained):

        if restrained == True:
            strain_type = "Restrained"
            self.laminate.ply_data["restrained_residual_strain_laminate_coordinate_system"] = self.laminate.ply_data.apply(lambda row: -row["thermal_strain_laminate_coordinate_system"], axis=1)

        elif restrained == False:
            strain_type = "Unrestrained"
            # Calculate the strain due to curvature for each ply within the laminate.
            self.laminate.ply_data["unrestrained_residual_strain_laminate_coordinate_system"] = self.laminate.ply_data.apply(lambda row: self.laminate.laminate_data["common_thermal_strain_laminate"] - row["thermal_strain_laminate_coordinate_system"], axis=1)

        if self.laminate.print_output == True:
            self.laminate.print_header(f"{strain_type} Residual Ply Strain in the Laminate Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, f"{strain_type.lower()}_residual_strain_laminate_coordinate_system", header="", var_name="(\epsilon^R_{{xyz}})", after=True, scientific=True)

        return self
    
    def calculate_residual_strains_for_each_ply_material_coordinate_system(self, restrained):

        if restrained == True:
            strain_type = "Restrained"
        elif restrained == False:
            strain_type = "Unrestrained"

        self.laminate.ply_data[f"{strain_type.lower()}_residual_strain_material_coordinate_system"] = self.laminate.ply_data.apply(lambda row: row["transformation_matrix"] @ row[f"{strain_type.lower()}_residual_strain_laminate_coordinate_system"], axis=1)
        
        if self.laminate.print_output == True:
            self.laminate.print_header(f"{strain_type} Residual Strain in the Material Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, f"{strain_type.lower()}_residual_strain_material_coordinate_system", header="", var_name="(\epsilon^R_{{123}})", after=True, scientific=True, unit="")

        return self
        
    # A function to calculate the unrestrained residual thermal stresses within each ply, given the unrestrained thermal strains.
    def calculate_residual_stresses_for_each_ply_material_coordinate_system(self, restrained):

        if restrained == True:
            stress_type = "Restrained"
        elif restrained == False:
            stress_type = "Unrestrained"

        self.laminate.ply_data[f"{stress_type.lower()}_residual_stress_material_coordinate_system_mpa"] = self.laminate.ply_data.apply(lambda row: (self.laminate.ply_stiffness_matrix_material_coordinate_system @ row[f"{stress_type.lower()}_residual_strain_material_coordinate_system"]), axis=1)

        if self.laminate.print_output == True:
            self.laminate.print_header(f"{stress_type} Stress in the Material Coordinate System for Each Ply:")
            self.laminate.print_matrix_for_each_ply(self.laminate.ply_data, f"{stress_type.lower()}_residual_stress_material_coordinate_system_mpa", header="", var_name=f"(\sigma^R_{{123}})", unit="MPa", after=True)

        return self

import ast
import itertools
import pandas as pd
import numpy as np
from IPython.display import display, Latex
from src.LaminateThermalAnalysis import LaminateThermalAnalysis
from src.LaminatePressureAnalysis import LaminatePressureAnalysis

class LaminateAnalysis:

    def __init__(self, stacking_sequence, analysis_type, print_output=True):

        self.stacking_sequence = stacking_sequence
        self.print_output = print_output
        self.degrees = u"\N{DEGREE SIGN}"
        self.laminate_data = {}
        self.analysis_parameters = {
            "room_temperature_c": 20,
            "pressure_vessel_outer_diameter_mm": 200,
            "pressure_vessel_wall_thickness_mm": 4,
            "pressure_vessel_internal_pressure_mpa": 1.0,
            "student_number": 2247539,
            "analysis_type": analysis_type,
            "numerical_tolerance": 1e-4
        }
        self.material_properties = {
            "elastic_modulus_fibre_mpa": 276 * 1000,
            "elastic_modulus_matrix_mpa": 4.67 * 1000,
            "poissons_ratio_fibre": 0.2,
            "poissons_ratio_matrix": 0.37,
            "coeff_thermal_expansion_fibre_per_k": -0.3e-6,
            "coeff_thermal_expansion_matrix_per_k": 33e-6,
            "volume_fraction_fibre": 0.6,
            "volume_fraction_matrix": 0.4,
            "tensile_strength_fibre_direction_mpa": 2330,
            "tensile_strength_transverse_direction_mpa": 62,
            "compressive_strength_fibre_direction_mpa": 1200,
            "compressive_strength_transverse_direction_mpa": 200,
            "shear_strength_mpa": 120
        }

        self.thermal_analysis = LaminateThermalAnalysis(self)
        self.pressure_analysis = LaminatePressureAnalysis(self)
        self.reuter_matrix = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 2]])
        self.reuter_matrix_inverse = np.linalg.inv(self.reuter_matrix)
        self.return_dataframe = pd.DataFrame([[0, 0, 0, 0]], columns=[
            "analysis_id",
            "stacking_sequence",
            "first_ply_failure",
            "final_ply_failure"
        ])
        self.analysis_id = 1
        self.analysis_initialised = False

    def print_header(self, header="", sep_count=80):
        # Function to print a header. Prints a line of dashes, followed by the header, followed by another line of dashes.
        # If no header is specified, then only a line of dashes is printed.
        print("-" * sep_count)
        if header:
            print(header)
            print("-" * sep_count)

    def print_result(self, text, value, places, units="", scientific=False, value_start=70, padding_value=1):
        # Function to print a line of results. The description, value, units and the number of decimal places are specified.
        # Ensures that everything ins aligned and easily readable.

        if not isinstance(value, float):
            formatted_value = value
        else:
            if scientific:
                formatted_value = f"{value:,.{places}e}"
            else:
                formatted_value = f"{value:,.{places}f}"            

        spaces_text = " " * (value_start - len(text) - len(str(formatted_value)))
        spaces_value = " " * padding_value
        print(f"{text}{spaces_text}{formatted_value}{spaces_value}{units}")

    def display_matrix(self, matrix, decimals=2, scientific=False, header="", var_name="A", unit="", before=False, after=False):
        # Function to print a matrix in LaTeX format.

        if scientific:
            format_str = '{:,.' + str(decimals) + 'e}'
        else:
            format_str = '{:,.' + str(decimals) + 'f}'

        formatted_matrix = [[format_str.format(num) for num in row] for row in matrix]
        latex_matrix = '\\begin{pmatrix}' + ' \\\\ '.join([' & '.join(row) for row in formatted_matrix]) + '\\end{pmatrix}'

        # Combining all parts into a full LaTeX string
        full_latex = '$' + '\\begin{aligned}' + var_name + ' = ' + latex_matrix + '\\end{aligned}' + f'\,\,\,{unit} $'

        if before == 1:
            self.print_header()
        if header != "":
            print(header)
        
        display(Latex(full_latex))
        if after:
            self.print_header()

    def print_matrix_for_each_ply(self, ply_data, column, var_name, header="", unit="", before=False, after=False, scientific=False):
        # Call the display_matrix function to print a matrix for each ply in the laminate.
        for index, row in ply_data.iterrows():
            self.display_matrix(row[column], header=header, var_name=f"{var_name}_{row['ply_number']}", unit=unit, before=before, after=False, scientific=scientific)
        self.print_header()

    def create_laminate_dataframe(self):
        # This function creates a DataFrame for the laminate specified, with one row for each ply.

        # Get the total stacking sequence for the laminate from the sequence provided, assuming a symmetric laminate.
        self.stacking_sequence = self.stacking_sequence + self.stacking_sequence[::-1]

        # Define the stacking sequence for the ply based on the ply orientations above. Ply 8 is at the top and ply 1 is at the bottom of the laminate.
        self.ply_data_dict = {
            "ply_number": list(reversed(np.arange(1, len(self.stacking_sequence)+1))),
            "ply_orientation_degrees": self.stacking_sequence,
            "ply_thickness_mm": [0.5] * len(self.stacking_sequence)
        }

        # Create a pandas DataFrame for the laminate, with a row for each ply.
        self.ply_data = pd.DataFrame(self.ply_data_dict)

        # Get a list of the unique ply orientations within the stack.
        self.ply_angles = np.sort(self.ply_data["ply_orientation_degrees"].unique())[::-1]

        return self
    
    def calculate_shear_moduli_of_fibre_and_matrix(self):
        # This function calculates the shear modulus for the fibre and the matrix, assuming fibre and matrix isotropy.

        # Calculate the shear modulus for the fibre and the matrix using the equation G = E / (2 (1 + v)).
        self.material_properties["shear_modulus_fibre_mpa"] = self.material_properties["elastic_modulus_fibre_mpa"] / (2 * (1 + self.material_properties["poissons_ratio_fibre"]))
        self.material_properties["shear_modulus_matrix_mpa"] = self.material_properties["elastic_modulus_matrix_mpa"] / (2 * (1 + self.material_properties["poissons_ratio_matrix"]))

        if self.print_output:
            self.print_header("Shear Moduli for Composite Fibre and Matrix (Assuming Fibre and Matrix Isotropy):")
            self.print_result("Fibre Shear Modulus (G_fibre):", self.material_properties["shear_modulus_fibre_mpa"], 0, "MPa")
            self.print_result("Matrix Shear Modulus (G_matrix):", self.material_properties["shear_modulus_matrix_mpa"], 0, "MPa")
            self.print_header()

        return self
    
    def calculate_ply_material_properties(self):
        # This function calculates the material properties for each individual ply. This involves combining the fibre and matrix properties
        # to calculate properties for each ply in terms of the longitudinal and transverse directions to the fibres.

        # Assign material properties from the "material_properties" dictionary to individual variables to improve formula readability.
        e_f = self.material_properties["elastic_modulus_fibre_mpa"]
        e_m = self.material_properties["elastic_modulus_matrix_mpa"]
        g_f = self.material_properties["shear_modulus_fibre_mpa"]
        g_m = self.material_properties["shear_modulus_matrix_mpa"]
        v_f = self.material_properties["volume_fraction_fibre"]
        v_m = self.material_properties["volume_fraction_matrix"]
        nu_f = self.material_properties["poissons_ratio_fibre"]
        nu_m = self.material_properties["poissons_ratio_matrix"]
        
        # Calculate E1 (elastic modulus in the fibre direction) using Equation 3.7 from Ref. [2] (Page 127).
        e_1 = (e_f * v_f) + (e_m * v_m)

        # Calculate E2 (elastic modulus in the transverse direction) using Equation 3.13 from Ref. [2] (Page 129).
        e_2 = (e_f * e_m) / ((v_f * e_f) + (v_m * e_m))

        # Calculate G12 (in-plane shear modulus) using Equation 3.26 from Ref. [2] (Page 134).
        g_12 = (g_f * g_m) / ((v_m * g_f)+ (v_f * g_m))

        # Calculate v12 and v21 (major Poisson's ratio) using Equation 3.19 from Ref. [2] (Page 132).
        nu_12 = (nu_m * v_m) + (nu_f * v_f)

        # Assign the newly calculated material properties into the "material_properties" dictionary.
        self.material_properties["elastic_modulus_1_mpa"] = e_1
        self.material_properties["elastic_modulus_2_mpa"] = e_2
        self.material_properties["shear_modulus_12_mpa"] = g_12
        self.material_properties["poissons_ratio_12"] = nu_12

        if self.print_output:
            # Print results.
            self.print_header("Ply Material Properties in the Material Coordinate System (123):")
            self.print_result("Elastic Modulus Along Fibres (E1):", e_1, 0, "MPa")
            self.print_result("Elastic Modulus Transverse to Fibres (E2):", e_2, 0, "MPa")
            self.print_result("In-Plane Shear Modulus (G12):", g_12, 0, "MPa")
            self.print_result("Major Poisson's ratio (v12):", nu_12, 3)
            self.print_header()

        return self
    
    def calculate_ply_stiffness_matrix(self):
        # This function defines a stiffness matrix for each ply in the material coordinate system, using previously defined material properties.

        # Assign material properties from the "material_properties" dictionary to individual variables to improve formula readability.
        e_1 = self.material_properties["elastic_modulus_1_mpa"]
        e_2 = self.material_properties["elastic_modulus_2_mpa"]
        g_12 = self.material_properties["shear_modulus_12_mpa"]
        nu_12 = self.material_properties["poissons_ratio_12"]

        delta = 1 - ((nu_12**2 * e_2) / e_1)

        # Calculate the stiffness matrix components from the material properties using Equations from XXX.
        q_11 = e_1 / delta
        q_22 = e_2 / delta
        q_12 = q_21 = nu_12 * e_2 / delta
        q_33 = g_12

        # Assemble the individual stiffness matrix components into the overall stiffness matrix (NumPy array).
        self.ply_stiffness_matrix_material_coordinate_system = np.array([
            [ q_11,   q_12,      0 ],
            [ q_21,   q_22,      0 ],
            [    0,      0,   q_33 ]

        ])

        if self.print_output:
            # Print results.
            self.print_header("Ply Stiffness Matrix in the Material Coordinate System (123):")
            self.display_matrix(self.ply_stiffness_matrix_material_coordinate_system, var_name="\mathbf Q_{{123}}", after=True, unit="MPa", decimals=0)

        return self
    
    def create_transformation_matrices_for_laminate(self):
        # Function to calculate a set of transformation matrices for each ply orientation within the laminate.
        # T, T inverse, and T inverse transpose are calculated for each orientation.

        def create_transformation_matrix_for_each_ply(angle_degrees):
            # Function to generate a transformation matrix for a specified angle theta, given in degrees.

            # Calculate cos theta and sin theta.
            cos = np.cos(np.radians(angle_degrees))
            sin = np.sin(np.radians(angle_degrees))

            # Create a transformation matrix from the values calculated above, using Equation 2.30 from Ref. [1] (Page 17).
            transformation_matrix = np.array([
                [    cos**2,    sin**2,       2*cos*sin ],
                [    sin**2,    cos**2,      -2*cos*sin ],
                [  -cos*sin,   cos*sin,   cos**2-sin**2 ]
            ])

            return transformation_matrix

        # Initialise an empty dictionary to hold the transformation matrices temporarily.
        ply_angle_data = {}

        # For each ply orientation within the stack:
        for angle in self.ply_angles:

            # Initialise an empty dictionary to hold the transformation matrices for that orientation.
            ply_angle_data[angle] = {}

            # Create the transformation matrix for that orientation, along with the inverse and the inverse transpose.
            t = create_transformation_matrix_for_each_ply(angle)
            t_inv = np.linalg.inv(t)
            t_inv_tra = t_inv.T
            
            # Save these matrices into the storage dictionary for that specific ply orientation.
            ply_angle_data[angle]["transformation_matrix"] = t
            ply_angle_data[angle]["transformation_matrix_inverse"] = t_inv
            ply_angle_data[angle]["transformation_matrix_inverse_transpose"] = t_inv_tra

            # Print results.
            if self.print_output:
                self.print_header(f"Transformation Matrices for a Ply Orientation of {angle}{self.degrees}:")
                self.display_matrix(t, var_name=f"\mathbf{{T}}_{{{angle}}}")
                self.display_matrix(t_inv, var_name=f"\mathbf{{T}}^{{-1}}_{{{angle}}}")
                self.display_matrix(t_inv_tra, var_name=f"\mathbf{{T}}^{{-T}}_{{{angle}}}")

        if self.print_output:
            self.print_header()

        # Go through the plies DataFrame, and assign the correct transformation matrix to each ply, based on its orientation.
        for matrix in ["transformation_matrix", "transformation_matrix_inverse", "transformation_matrix_inverse_transpose"]:
            self.ply_data[matrix] = self.ply_data["ply_orientation_degrees"].map(lambda x: ply_angle_data.get(x, {}).get(matrix, x))

        return self
    
    def transform_stiffness_matrix_for_each_ply(self):
        # Function to transform the stiffness matrix for each ply orientation from the material to the laminate coordinate system.

        # Initialise an empty dictionary to hold the transformation matrices temporarily.
        ply_angle_data = {}

        if self.print_output:
            self.print_header("Stiffness Matrices for Each Ply Orientation in the Laminate Coordinate System:")

        # For each ply orientation within the stack:
        for angle in self.ply_angles:

            # Initialise an empty dictionary to hold the transformation matrices for that orientation.
            ply_angle_data[angle] = {}

            # Get the previously calculated values for T inverse, and T inverse transposed, from the ply data dictionary.
            t_inv = self.ply_data.loc[self.ply_data["ply_orientation_degrees"] == angle, "transformation_matrix_inverse"].iloc[0]
            t_inv_tra = self.ply_data.loc[self.ply_data["ply_orientation_degrees"] == angle, "transformation_matrix_inverse_transpose"].iloc[0]

            # Transform the stiffness matrix by pre-multiplying by T inverse, then post-multiplying with T inverse transposed.
            ply_stiffness_matrix_laminate_coordinate_system = t_inv @ self.ply_stiffness_matrix_material_coordinate_system @ t_inv_tra

            # Save these matrices into the storage dictionary for that specific ply orientation.
            ply_angle_data[angle]["stiffness_matrix_laminate_coordinate_system"] = ply_stiffness_matrix_laminate_coordinate_system

            # Print results.
            if self.print_output:
                self.display_matrix(ply_stiffness_matrix_laminate_coordinate_system, header=f"Stiffness Matrix for a Ply Orientation of {angle}{self.degrees}:", var_name=f"\mathbf{{Q}}_{{{angle}}}", before=False, after=False, decimals=0, unit="MPa")
                self.print_header()

        # Go through the plies DataFrame, and assign the correct transformation matrix to each ply, based on its orientation.
        self.ply_data["stiffness_matrix_laminate_coordinate_system"] = self.ply_data["ply_orientation_degrees"].map(lambda x: ply_angle_data.get(x, {}).get("stiffness_matrix_laminate_coordinate_system", x))

        return self
    
    def calculate_distances_to_middle_ply_for_each_ply(self):
        # This function calculates the distances from the midplane of the laminate to the top, bottom, and middle points of the ply.
        # The distances above the midplane are positive and the distances below the midplane are negative.

        # Calculate the midplane of the laminate using the highest and lowest ply numbers (8 and 1). As there are an even number of plies, the midplane lies halfway between ply 4 and ply 5.
        top_ply = self.ply_data["ply_number"].max()
        bot_ply = self.ply_data["ply_number"].min()
        mid_ply = (top_ply + bot_ply) / 2
        
        # Calculate the distance between the midplane of the laminate to the top, bottom, and middle of each individual ply.
        self.ply_data["distance_to_mid_surface_mm"] = (self.ply_data["ply_number"] - mid_ply) * self.ply_data["ply_thickness_mm"] 

        # Print results.
        if self.print_output:
            self.print_header("Distance from the Midplane of the Laminate to the Midplane of Each Ply:")

            for index, row in self.ply_data.iterrows():
                self.print_result(f"Ply {row['ply_number']}:", row["distance_to_mid_surface_mm"], 2, units="mm")
            self.print_header()

        return self
    
    def calculate_a_b_d_matrices_for_laminate(self):
        # This function calculates the A, B, and D matrices for the laminate, which are necessary in later calculation steps.

        # Get the A matrix contribution for the ply by multiplying the ply stiffness matrix by the ply thickness (Equation 6.20 from Ref. [3], Page 181).
        self.ply_data["ply_a_matrix_expression"] = self.ply_data["stiffness_matrix_laminate_coordinate_system"] * self.ply_data["ply_thickness_mm"]

        # Set the B matrix contribution for the ply to zero. This isn't correct, but we know that the B matrix for the laminate as a whole
        # will be zero, as it is symmetric and balanced. Therefore, there is no need to calculate it here.
        self.ply_data['ply_b_matrix_expression'] = self.ply_data.apply(lambda x: np.zeros((3, 3)), axis=1)

        # Get the D matrix contribution for the ply by multiplying the negative ply stiffness matrix by the ply thickness multiplied by the distance from the midline of the laminate to the midline of the ply (Equation 6.20 from Ref. [3], Page 181).
        self.ply_data["ply_d_matrix_expression"] = self.ply_data["stiffness_matrix_laminate_coordinate_system"] * ((self.ply_data["ply_thickness_mm"] * (self.ply_data["distance_to_mid_surface_mm"] ** 2)) + ((1/12) * (self.ply_data["ply_thickness_mm"] ** 3)))

        if self.print_output:
            self.print_header("A, B, and D Matrices for the Overall Laminate:")

        for m in ["a", "b", "d"]:

            matrix_units = {
                "a": "MPa\,mm",
                "b": "MPa\, mm^2",
                "d": "MPa\, mm^3"
            }

            # Calculate the A, B, and D matrices for the laminate by summing the contributions from ecah ply.
            self.laminate_data[f"{m}_matrix"] = self.ply_data[f"ply_{m}_matrix_expression"].sum()

            # Calculate the inverse matrix.
            try:
                self.laminate_data[f"{m}_matrix_inverse"] = np.linalg.inv(self.laminate_data[f"{m}_matrix"])
            except Exception:
                self.laminate_data[f"{m}_matrix_inverse"] = None

            # Print results.
            if self.print_output:

                self.display_matrix(self.laminate_data[f"{m}_matrix"], header="", var_name=f"\mathbf{{{m.upper()}}}", unit=matrix_units[m], decimals=0)

                if self.laminate_data[f"{m}_matrix_inverse"] is None:
                    print(f"{m.upper()} is singular and cannot be inverted.")
                    self.print_header()

                else:
                    self.display_matrix(self.laminate_data[f"{m}_matrix_inverse"], var_name=f"\mathbf{{{m.upper()}}}^{{-1}}", decimals=2, scientific=True, after=True)

        return self
    
    def initialise_analysis(self):

        self.print_output = False

        # Calculate all the required thermal stress parameters for the laminate, and define all required matrices, as in the accompanying notebook.
        self.create_laminate_dataframe()
        self.calculate_shear_moduli_of_fibre_and_matrix()
        self.calculate_ply_material_properties()
        self.thermal_analysis.calculate_coefficients_of_thermal_expansion()
        self.calculate_ply_stiffness_matrix()
        self.create_transformation_matrices_for_laminate()
        self.transform_stiffness_matrix_for_each_ply()
        self.calculate_distances_to_middle_ply_for_each_ply()
        self.calculate_a_b_d_matrices_for_laminate()
        self.thermal_analysis.calculate_free_thermal_strains_for_all_plies_material_coordinate_system()
        self.thermal_analysis.calculate_free_thermal_strains_for_each_ply_laminate_coordinate_system()
        self.thermal_analysis.calculate_free_thermal_load_for_each_ply_laminate_coordinate_system()
        self.thermal_analysis.calculate_free_thermal_load_for_laminate()
        self.thermal_analysis.calculate_common_thermal_strain_for_laminate();
        
        return self
    
    def run_thermal_analysis(self):

        self.print_output = False

        if not self.analysis_initialised:
            self.initialise_analysis()
            self.analysis_initialised = True

        self.thermal_analysis.calculate_residual_strains_for_each_ply_laminate_coordinate_system(restrained=False)
        self.thermal_analysis.calculate_residual_strains_for_each_ply_material_coordinate_system(restrained=False)
        self.thermal_analysis.calculate_residual_stresses_for_each_ply_material_coordinate_system(restrained=False)
        self.thermal_analysis.calculate_residual_strains_for_each_ply_laminate_coordinate_system(restrained=True)
        self.thermal_analysis.calculate_residual_strains_for_each_ply_material_coordinate_system(restrained=True)
        self.thermal_analysis.calculate_residual_stresses_for_each_ply_material_coordinate_system(restrained=True)

        return self

    def run_pressure_analysis(self, opt=False, increment=2.5, hashin=True, tsai_hill=True):

        self.print_output = False

        if not self.analysis_initialised:
            self.initialise_analysis()
            self.analysis_initialised = True

        # Set the parameters required for the burst pressure analysis, to track whether each ply has failed or not, and if the entire laminate has failed.
        self.composite_failed = False
        self.pressure_analysis.initialise_failure_columns()

        # While the composite has not failed (i.e. there is still at least one un-failed ply), increment the pressure by 0.5 MPa and calculate the burst pressure.
        while not self.composite_failed:

            self.analysis_parameters["pressure_vessel_internal_pressure_mpa"] += increment
            self.pressure_analysis.calculate_laminate_pressure_stresses_and_loads()
            self.pressure_analysis.combine_pressure_and_thermal_loads()
            self.pressure_analysis.calculate_total_common_strain()
            self.pressure_analysis.calculate_total_strain_for_each_ply_laminate_coordinate_system()
            self.pressure_analysis.calculate_total_strain_for_each_ply_material_coordinate_system()
            self.pressure_analysis.calculate_final_stresses_for_each_ply_material_coordinate_system()
            self.pressure_analysis.check_ply_failure(tsai_hill=tsai_hill, hashin=hashin)

        # Get the minimum and maximum failure stresses for all plies within the laminate.
        self.first_ply_failure_stress_mpa = self.ply_data["ply_failure_pressure"].min()
        self.final_ply_failure_stress_mpa = self.ply_data["ply_failure_pressure"].max()

        if not opt:
            self.pressure_analysis.report_ply_failures()

        return self
        
    def optimize_stacking_sequence_stage_one(self):
        
        # Initialise the minimum and maximum burst pressure to zero for the laminate.
        self.max_burst_pressure_first = 0
        self.max_burst_pressure_final = 0

        # Generate a set of possible unique stacking sequences for a set of four plies (which is then mirrored to create a symmetric laminate with eight plies).
        combinations = list(itertools.combinations_with_replacement(list(range(-90, 91, 10)), 4))
        combination_number = len(combinations)

        for combination in combinations:
            
            print(f"Combination {self.analysis_id} of {combination_number}: {combination}", end="\r")

            self.analysis_initialised = False
            # For each possible stacking sequence, find the maximum burst pressure using the function above.
            self.stacking_sequence = combination
            self.analysis_parameters["pressure_vessel_internal_pressure_mpa"] = 0.0
            self.run_pressure_analysis(opt=True)

            # Define a new row for the return DataFrame, with the analysis number, stacking sequence, and first and last ply failure stresses.
            new_row = [
                self.analysis_id,
                self.stacking_sequence,
                self.first_ply_failure_stress_mpa,
                self.final_ply_failure_stress_mpa
            ]
            # Append the new row to the return DataFrame.
            self.return_dataframe = pd.concat([self.return_dataframe, pd.DataFrame([new_row], columns=self.return_dataframe.columns)], ignore_index=True)

            # For every 250 analysis points, save the result to a DataFrame, then increment the analysis point.
            if self.analysis_id % 250 == 0:
                self.return_dataframe.to_csv("./results/laminate_optimisation_stage_one.csv")
            self.analysis_id += 1

        # After all combinations have been tested, save the results to a DataFrame.
        self.return_dataframe.to_csv("./results/laminate_optimisation_stage_one.csv")

    def optimize_stacking_sequence_stage_two(self):

        # Read in the optimisation data from stage one.
        df_laminate = pd.read_csv("./results/laminate_optimisation_stage_one.csv")

        # Sort the data and take the top 2.5% of final ply failure.
        df_laminate.sort_values("final_ply_failure", ascending=False, inplace=True)
        top_two_point_five_percent = int(len(df_laminate) * 0.025)
        df_laminate = df_laminate.head(top_two_point_five_percent)

        # Initialise the minimum and maximum burst pressure to zero for the laminate.
        self.max_burst_pressure_first = 0
        self.max_burst_pressure_final = 0

        # Set the combinations to test to be the top 2.5% of stacking sequences.
        combinations = list(df_laminate['stacking_sequence'].apply(lambda x: ast.literal_eval(x)[:4]))
        combination_number = len(combinations)

        # Rerun the optimization exercise, with a lower stress increment of 0.5 MPa.
        for combination in combinations:
            
            print(f"Combination {self.analysis_id} of {combination_number}: {combination}", end="\r")

            self.analysis_initialised = False
            # For each possible stacking sequence, find the maximum burst pressure using the function above.
            self.stacking_sequence = combination
            self.analysis_parameters["pressure_vessel_internal_pressure_mpa"] = 0.0
            self.run_pressure_analysis(opt=True, increment=0.1)

            # Define a new row for the return DataFrame, with the analysis number, stacking sequence, and first and last ply failure stresses.
            new_row = [
                self.analysis_id,
                self.stacking_sequence,
                self.first_ply_failure_stress_mpa,
                self.final_ply_failure_stress_mpa
            ]
            # Append the new row to the return DataFrame.
            self.return_dataframe = pd.concat([self.return_dataframe, pd.DataFrame([new_row], columns=self.return_dataframe.columns)], ignore_index=True)

            # For every 250 analysis points, save the result to a DataFrame, then increment the analysis point.
            if self.analysis_id % 250 == 0:
                self.return_dataframe.to_csv("./results/laminate_optimisation_stage_two.csv")
            self.analysis_id += 1

        # After all combinations have been tested, save the results to a DataFrame.
        self.return_dataframe.to_csv("./results/laminate_optimisation_stage_two.csv")

        best_row = self.return_dataframe.sort_values(["final_ply_failure", "first_ply_failure"], ascending=[False, False]).iloc[0]

        self.print_header("Optimized Stacking Sequence for Laminate:")
        self.print_result("Stacking Sequence:", best_row["stacking_sequence"], places=0, units="")
        self.print_result("First Ply Failure:", round(best_row["first_ply_failure"], 2), places=2, units="MPa")
        self.print_result("Final Ply Failure:", round(best_row["final_ply_failure"], 2), places=2, units="MPa")
        self.print_header()

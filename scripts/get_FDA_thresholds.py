import argparse
import csv
import numpy as np
import os
import pandas as pd
import sys


# Notes
"""
Generates a tsv file containing the FDA quality thresholds for the 
Gemonics Review Report. This script works with various trials and 
includes optional argument flags in case of werid naming conventions.

Author: Evelyn Schmidt
Date: August 2023
"""


# ---- PARSE ARGUMENTS -------------------------------------------------------
# Parses command line arguments
# Enables user help
# Future impovements: require the user to enter either the WB OR the list of files
def parse_arguments():
    # Parse command line arugments
    parser = argparse.ArgumentParser(description='Get FDA qc stats from various files and determine if they pass or fail.')

    parser.add_argument('-WB',
                        help='the path to the gcp_immuno folder of the trial you wish to tun script on, defined as WORKING_BASE in envs.txt')

    # The name of the final results folder 
    parser.add_argument('-f', "--fin_results", help="Name of the final results folder in gcp immuno")

    # Allows user to specify direct path to every file in case of werid naming convention
    parser.add_argument("--n_dna", help="file path for aligned normal dna FDA report table")
    parser.add_argument("--t_dna", help="file path for aligned tumor dna FDA report table")
    parser.add_argument("--t_rna", help="file path for aligned tumor rna FDA report table")
    parser.add_argument("--una_n_dna", help="file path for unaligned normal dna FDA report table")
    parser.add_argument("--una_t_dna", help="file path for unaligned tumor dna FDA report table")
    parser.add_argument("--una_t_rna", help="file path for unaligned tumor rna FDA report table")
    parser.add_argument("--somalier", help="file path for Somalier results for sample tumor/normal sample relatedness (concordance.somalier.pairs.tsv)")
    parser.add_argument("--contam_n", help="file path for VerifyBamID results for contamination the normal sample")
    parser.add_argument("--contam_t", help="file path for VerifyBamID results for contamination the tumor dna sample")
    parser.add_argument("--o", help="Output folder")

    return(parser.parse_args())


# ---- RESHAPE QUALITY THRESHOLDS --------------------------------------------
# Reads file with thresholds and sets up a dataframe for recording case specfic values
def reshape_quality_thresholds(fda_quality_thresholds):
        # Split 'Column1' into two columns based on "("
    fda_quality_thresholds[['Criteria_1', 'File']] = fda_quality_thresholds.Criteria.str.split('(', expand=True)
    # Remove parentheses from the 'Column1' values
    fda_quality_thresholds['File'] = fda_quality_thresholds['File'].str.replace(r'\(|\)', '', regex=True)
    # Split ro
    fda_quality_thresholds = fda_quality_thresholds.drop('File', axis=1) \
            .join(fda_quality_thresholds['File'] \
            .str \
            .split('/', expand=True) \
            .stack() \
            .reset_index(level=1, drop=True).rename('File')) \
            .reset_index(drop=True)

    # Add "DNA" after "tumor" if "DNA" is not already present
    mask = ~fda_quality_thresholds['File'].str.contains('DNA|RNA')
    fda_quality_thresholds.loc[mask, 'File'] = fda_quality_thresholds.loc[mask, 'File'].str.replace('tumor', 'tumor DNA')

    # Replace ''Criteria' values with ''Criteria_1' values
    fda_quality_thresholds['Criteria'] = fda_quality_thresholds['Criteria_1']


    fda_quality_thresholds['File'] = fda_quality_thresholds['File'].str.rstrip(')') # Remove closing parenthese 
    fda_quality_thresholds['Criteria'] = fda_quality_thresholds['Criteria'].str.strip() # Remove extra space at the end of Criteria
    fda_quality_thresholds['File'] = fda_quality_thresholds['File'].str.strip() # Remove extra space at the end of File

    # Delete 'Criteria_1
    qc = fda_quality_thresholds.drop('Criteria_1', axis=1)

    return(qc)



# ---- GET VALUES ------------------------------------------------------------
# Gets values for various files and places them in the dataframe
def get_values(qc, normal_dna, tumor_dna, tumor_rna, unalgined_normal_dna, unalgined_tumor_dna, unalgined_tumor_rna, somalier, contamination_normal, contamination_tumor):
    normal_temp = qc[qc.File == 'normal DNA']
    normal_temp = pd.merge(normal_temp , normal_dna, on="Criteria", how='left')

    tumor_temp = qc[qc.File == 'tumor DNA']
    tumor_temp = pd.merge(tumor_temp , tumor_dna, on="Criteria", how='left')

    rna_temp = qc[qc.File == 'tumor RNA']
    rna_temp = pd.merge(rna_temp, tumor_rna, on="Criteria", how='left')

    qc = pd.concat([normal_temp, tumor_temp, rna_temp], ignore_index =True)

    qc['Pass'] = ''
    qc = qc.astype({'Value':'float'})


    # get total number of reads
    # NOTE: TOTAL_READS is reported as the number of READ PAIRS, not individual reads (R1 + R2).
    # This was a deliberate decision, even though Picard's TOTAL_READS counts individual reads.
    # The value comes from the "Total Number of Reads" row of the unaligned table1.csv, which has
    # one column per FASTQ file (e.g. Lane1_R1, Lane1_R2, Lane2_R1, Lane2_R2). R1 and R2 of a lane
    # have the same count, so the unique counts are summed to count each lane's pairs once.
    # The aligned tables' "Total Read Count" is R1 + R2, i.e. 2x this value, so it is NOT used here.
    # Caveat: if two lanes happen to have identical read counts, set() would drop one of them.
    total_number_reads_normal = unalgined_normal_dna.loc[unalgined_normal_dna["Sample Name"] == "Total Number of Reads"].values[0]
    total_number_reads_normal = np.delete(total_number_reads_normal, 0)
    total_number_reads_normal_uniq = list(set(total_number_reads_normal))
    total_number_reads_normal_uniq = [int(x) for x in total_number_reads_normal_uniq]
    total_reads_normal = sum(total_number_reads_normal_uniq)
    qc.loc[(qc["Criteria"] == "TOTAL_READS") & (qc["File"] == "normal DNA"), "Value"] = total_reads_normal

    total_number_reads_tumor = unalgined_tumor_dna.loc[unalgined_tumor_dna["Sample Name"] == "Total Number of Reads"].values[0]
    total_number_reads_tumor = np.delete(total_number_reads_tumor, 0)
    total_number_reads_tumor_uniq = list(set(total_number_reads_tumor))
    total_number_reads_tumor_uniq = [int(x) for x in total_number_reads_tumor_uniq]
    total_reads_tumor = sum(total_number_reads_tumor_uniq)
    qc.loc[(qc["Criteria"] == "TOTAL_READS") & (qc["File"] == "tumor DNA"), "Value"] = total_reads_tumor

    total_number_reads_tumor_rna = unalgined_tumor_rna.loc[unalgined_tumor_rna["Sample Name"] == "Total Number of Reads"].values[0]
    total_number_reads_tumor_rna = np.delete(total_number_reads_tumor_rna, 0)
    total_number_reads_tumor_rna_uniq = list(set(total_number_reads_tumor_rna))
    total_number_reads_tumor_rna_uniq = [int(x) for x in total_number_reads_tumor_rna_uniq]
    total_reads_tumor_rna = sum(total_number_reads_tumor_rna_uniq)
    qc.loc[(qc["Criteria"] == "TOTAL_READS") & (qc["File"] == "tumor RNA"), "Value"] = total_reads_tumor_rna

    # Open the TSV file
    with open(somalier, 'r') as file:
        # Create a TSV reader object
        reader = csv.DictReader(file, delimiter='\t')
        
        # Get the first entry in the specified column
        for row in reader:
            first_entry = row['relatedness']
            break

        # maybe get rid of the normal DNA row
        qc.loc[(qc["Criteria"] == "Genotype Concordance"), "Value"] = float(first_entry)


    file_paths = [contamination_normal, contamination_tumor]

    for file_path in file_paths:
        with open(file_path, 'r') as file:
            # Create a TSV reader object
            reader = csv.DictReader(file, delimiter='\t')
            
            # Get the first entry in the specified column
            for row in reader:
                first_entry = row['FREEMIX']
                break

            if file_path == contamination_normal:
                qc.loc[(qc["Criteria"] == "Contamination Estimate") & (qc["File"] == "normal DNA"), "Value"] = float(first_entry)
            else:
                qc.loc[(qc["Criteria"] == "Contamination Estimate") & (qc["File"] == "tumor DNA"), "Value"] = float(first_entry)
    return(qc)


# ---- PERCENT TO FRACTION ---------------------------------------------------
# The FDA tables report PERCENT_DUPLICATION and PCT_PF_READS_ALIGNED as
# percentages (e.g. 54.13), while the other PCT_ metrics are fractions (0.541).
# Convert to a fraction so PASS/FAIL is evaluated in the same units as the other metrics.
# (main() converts all percent-type metrics back to percentages for the report.)
def percent_to_fraction(value, criteria):
    # A missing metric (NaN) is passed through and will be marked FAIL
    if pd.notna(value) and not 0 <= value <= 100:
        raise ValueError(f"{criteria} value {value} is not a percentage between 0 and 100")
    return value / 100


# ---- EVALUATE THRESHOLDS ---------------------------------------------------
# Evaluates the value of Criteria and adds PASS or FAIL status to dataframe
# Values of FDA thresholds are currently hard coded 
# -- future iterations could reolsve this
# convert to precentage for visualization -- loses some percision
def evaluate_thresholds(qc):
    
    for index, row in qc.iterrows():

        if (row["File"] == 'normal DNA') and (row["Criteria"] == 'TOTAL_READS'):
            if float(row["Value"])/100000000.00 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
                
            

        if (row["File"] == "tumor DNA") and (row["Criteria"] == "TOTAL_READS"):
            
            if float(row["Value"])/250000000.00 > 1:
                qc.at[index, "Pass"]  = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"

        if (row["File"] == "tumor RNA") and (row["Criteria"] == "TOTAL_READS"):
            
            if float(row["Value"])/200000000.00 > 1:
                qc.at[index, "Pass"]  = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"

        if row["Criteria"] == "PCT_USABLE_BASES_ON_TARGET":
            if float(row["Value"])/0.2 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"

            qc.at[index, "Value"] = round(row["Value"], 3)

            
            # qc.at[index, "Value"] = "{:.2%}".format(row["Value"]) # This line was to make a clear percentage, not needed

        if row["Criteria"] == "PCT_EXC_OFF_TARGET":
            if row["Value"]/0.60 < 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"

            qc.at[index, "Value"] = round(row["Value"], 3)

        if row["Criteria"] == "PERCENT_DUPLICATION":
            value = percent_to_fraction(row["Value"], row["Criteria"])
            if value < 0.40:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"

            qc.at[index, "Value"] = round(value, 3)


        if (row["File"] == 'normal DNA') and (row["Criteria"] == 'MEAN_TARGET_COVERAGE'):
            if row["Value"]/100.00 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)

        if (row["File"] == "tumor DNA") and (row["Criteria"] == "MEAN_TARGET_COVERAGE"):
            
            if row["Value"]/250.00 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)
        
        if row["Criteria"] == "PCT_TARGET_BASES_20X":
            if row["Value"]/0.95 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)

        if row["Criteria"] == "PCT_READS_ALIGNED_IN_PAIRS":
            if row["Value"]/0.95 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)
        
        if row["Criteria"] == "MEAN_INSERT_SIZE":
            if 125 <= row["Value"] <= 300:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)

        if row["Criteria"] == "PF_MISMATCH_RATE_1":
            if row["Value"]/0.0075 < 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL"
            qc.at[index, "Value"] = round(row["Value"], 3)

        if row["Criteria"] == "PF_MISMATCH_RATE_2":
            if row["Value"]/0.01 < 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL" 

            qc.at[index, "Value"] = round(row["Value"], 3)

        if row["Criteria"] == "PCT_PF_READS_ALIGNED":
            value = percent_to_fraction(row["Value"], row["Criteria"])
            if row["File"] != "tumor RNA":
                if value > 0.95:
                    qc.at[index, "Pass"] = "PASS"
                else:
                    qc.at[index, "Pass"] = "FAIL"
            else:
                if value > 0.85:
                    qc.at[index, "Pass"] = "PASS"
                else:
                    qc.at[index, "Pass"] = "FAIL"

            qc.at[index, "Value"] = round(value, 3)
                
        if row["Criteria"] == "Genotype Concordance":
            if row["Value"]/0.95 > 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL" 
            qc.at[index, "Value"] = round(row["Value"], 3)
        
        if row["Criteria"] == "Contamination Estimate":
            if row["Value"]/0.075 < 1:
                qc.at[index, "Pass"] = "PASS"
            else:
                qc.at[index, "Pass"] = "FAIL" 
            qc.at[index, "Value"] = round(row["Value"], 3)
            

    return qc
    


def main():

    args = parse_arguments()


    #sys.exit("Not a known trial\n")

    if args.fin_results:
        final_result = '/' + args.fin_results
    else:
        final_result = "/final_results"



    # Paths for various files needed
    if args.n_dna:
        normal_dna = pd.read_csv(args.n_dna, names=["Criteria", "Value"])
    else:
        normal_dna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/aligned_normal_dna/aligned_normal_dna_table2.csv', names=["Criteria", "Value"])

    # Reshaping some dataframe for join
    # maybe this could be a function since it is done three times
    normal_dna.loc[(normal_dna["Criteria"] == "Total Mapped Reads (%)"), "Criteria"] = "PCT_PF_READS_ALIGNED" # rename column so join works
    normal_dna['Value'] = normal_dna['Value'].str.rstrip(' (%)') # Remove  (%)


    if args.t_dna:
        tumor_dna = pd.read_csv(args.t_dna, names=["Criteria", "Value"])
    else:
        tumor_dna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/aligned_tumor_dna/aligned_tumor_dna_table2.csv', names=["Criteria", "Value"])

    tumor_dna.loc[(tumor_dna["Criteria"] == "Total Mapped Reads (%)"), "Criteria"] = "PCT_PF_READS_ALIGNED" # rename column so join works
    tumor_dna['Value'] = tumor_dna['Value'].str.rstrip(' (%)') # Remove  (%)

    if args.t_rna:
        tumor_rna = pd.read_csv(args.t_rna, names=["Criteria", "Value"])
    else:
        tumor_rna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/aligned_tumor_rna/aligned_tumor_rna_table3.csv', names=["Criteria", "Value"])

    tumor_rna.loc[(tumor_rna["Criteria"] == "Total mapped reads (%)"), "Criteria"] = "PCT_PF_READS_ALIGNED" # rename column so join works
    tumor_rna['Value'] = tumor_rna['Value'].str.rstrip(' (%)') # Remove  (%)

    # We are only using the unaligned values to get the total number of reads per sample
    # Is there are multiple files these are listed in separate columns
    if args.una_n_dna:
        unalgined_normal_dna = pd.read_csv(args.una_n_dna)
    else:
        unalgined_normal_dna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/unaligned_normal_dna/unaligned_normal_dna_table1.csv')
    if args.una_t_dna:
        unalgined_tumor_dna = pd.read_csv(args.una_t_dna)
    else:
        unalgined_tumor_dna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/unaligned_tumor_dna/unaligned_tumor_dna_table1.csv')

    if args.una_t_rna:
        unalgined_tumor_rna = pd.read_csv(args.una_t_rna)
    else:
        unalgined_tumor_rna = pd.read_csv(args.WB + final_result + '/qc/fda_metrics/unaligned_tumor_rna/unaligned_tumor_rna_table1.csv')

    if args.somalier:
        somalier = args.somalier
    else:
        somalier = args.WB + final_result + '/qc/concordance/concordance.somalier.pairs.tsv'

    if args.contam_n:
        contamination_normal = args.contam_n
    else:
        contamination_normal = args.WB + final_result + '/qc/normal_dna/normal.VerifyBamId.selfSM'

    if args.contam_t:
        contamination_tumor = args.contam_t
    else:
        contamination_tumor = args.WB + final_result + '/qc/tumor_dna/tumor.VerifyBamId.selfSM'



    try:
        fda_quality_thresholds = pd.read_csv("/opt/scripts/fda_quality_thresholds.csv")
    except:
        print("Running Locally, not in Docker")
        fda_quality_thresholds = pd.read_csv("scripts/fda_quality_thresholds.csv")
        print()

    qc = reshape_quality_thresholds(fda_quality_thresholds)

    qc = get_values(qc, normal_dna, tumor_dna, tumor_rna, unalgined_normal_dna, unalgined_tumor_dna, unalgined_tumor_rna, somalier, contamination_normal, contamination_tumor)

    # Keep the unrounded values; evaluate_thresholds() overwrites Value with rounded numbers
    raw_values = qc["Value"].copy()

    qc = evaluate_thresholds(qc)

    # Show percent-type metrics as percentages (e.g. "99.86%") so they match the Threshold column (e.g. ">95%").
    # PASS/FAIL above is evaluated on fractions; this only changes how the value is displayed.
    # PERCENT_DUPLICATION and PCT_PF_READS_ALIGNED already arrive as percentages; the rest are fractions.
    pct_rows = qc["Threshold for pass/failure"].str.strip().str.endswith("%")
    already_pct = qc["Criteria"].isin(["PERCENT_DUPLICATION", "PCT_PF_READS_ALIGNED"])
    pct_values = raw_values.where(already_pct, raw_values * 100)
    qc.loc[pct_rows, "Value"] = pct_values[pct_rows].map(lambda v: f"{v:.2f}%" if pd.notna(v) else v)

    qc = qc.sort_values('Criteria', ignore_index=True)
    
    pd.options.display.float_format = '{:.3f}'.format
    
    # First identify the TOTAL_READS rows
    total_reads_mask = qc['Criteria'] == 'TOTAL_READS'

    # Format these rows with commas and no decimal places
    qc.loc[total_reads_mask, 'Value'] = qc.loc[total_reads_mask, 'Value'].apply(lambda x: '{:,.0f}'.format(x))
    

    # Output location: --o if given, otherwise WB/../manual_review, otherwise the current folder
    if args.o:
        out_dir = args.o
    elif args.WB:
        out_dir = os.path.join(args.WB, '..', 'manual_review')
    else:
        out_dir = '.'
    qc.to_csv(os.path.join(out_dir, 'fda_quality_thresholds_report.tsv'), sep="\t", index=False)
    

    print(qc)



if __name__ == "__main__":
    main()



import os
import sys
import yaml
import logging
import shutil
from multiprocessing import cpu_count

def setup_paths():
    """Adds all necessary analysis tool directories to the Python path."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    tool_dirs = [
        'clean-pdb-tool',
        'scwrl-sidechain',
        'cavity-analyser',
        'interaction-analyser',
        'trajectory-analyser',
        'contact-map-analyser',
        'secondary-structure-analyser',
        'dielectric-analyser'
    ]
    for tool_dir in tool_dirs:
        sys.path.append(os.path.join(script_dir, tool_dir))

# --- Setup paths before any other imports ---
setup_paths()

# --- Now, import functions from the modularized scripts ---
from clean_pdb_tool_alldir import run_batch_cleaning
from batch_refine_sidechains_scwrl_tool import run_batch_scwrl
from ca_00_run_cavity_workflow import run_cavity_detection
from ca_01a_enrich_json_with_centroids import enrich_cavity_data
from ca_02_track_cavities import track_cavities
from ca_03_stitch_related_tracks import stitch_tracks
from ca_04_analyze_and_plot_results import analyze_and_plot_tracks
from ca_05_detect_events import detect_events
from ia_interaction_analysis import run_interaction_analysis
from ia_dynamic_analysis import run_dynamic_interaction_analysis
from ta_trajectory_analyser import run_trajectory_analysis
from cm_contact_map_analysis import run_contact_map_analysis
from cm_summarize_dynamics import summarize_contact_dynamics
from ssa_run_pross import run_secondary_structure_analysis
from ssa_analyze_dynamics import analyze_secondary_structure_dynamics
from ssa_generate_llm_summary import generate_llm_summary
from da_run_dielectric_analysis import run_dielectric_analysis
from da_summarize_dielectrics import summarize_dielectrics

def main():
    """The main director function for the analysis workflow."""
    # --- 1. Load Configuration and Set Up Environment ---
    with open('config.yaml', 'r') as f:
        config = yaml.safe_load(f)

    output_root = config['output_root_directory']
    analysis_run_dir = os.path.join(output_root, config['run_prefix'])

    def prepare_directory(path, step_name, enabled_flag):
        if enabled_flag:
            if os.path.exists(path):
                logging.info(f"Removing existing directory for {step_name}: {path}")
                shutil.rmtree(path)
            os.makedirs(path, exist_ok=True)
        else:
            os.makedirs(path, exist_ok=True)
            readme_path = os.path.join(path, "README-PLEASE.txt")
            with open(readme_path, 'w') as f:
                f.write(f"This directory was created for {step_name} analysis.\n")
                f.write("However, the analysis was switched off in the config.yaml file.\n")
            logging.info(f"Created README-PLEASE.txt in {path} as {step_name} is disabled.")

    os.makedirs(analysis_run_dir, exist_ok=True)
    log_file = os.path.join(analysis_run_dir, 'workflow.log')
    logging.basicConfig(level=logging.INFO, 
                        format='%(asctime)s - %(levelname)s - %(message)s',
                        handlers=[logging.FileHandler(log_file, mode='w'),
                                  logging.StreamHandler()])

    logging.info("--- Starting Protein Analysis Workflow ---")

    # --- Define and prepare all directories ---
    cleaned_pdb_dir = os.path.join(output_root, config['cleaned_pdb_dir_name'])
    scwrl_output_dir = os.path.join(output_root, config['scwrl_output_dir_name'])
    cavity_analysis_output_dir = os.path.join(analysis_run_dir, config['cavity_analysis_dir_name'])
    interaction_analysis_output_dir = os.path.join(analysis_run_dir, config['interaction_analysis_dir_name'])
    dynamic_interaction_output_dir = os.path.join(analysis_run_dir, config['dynamic_interaction_dir_name'])
    trajectory_analysis_output_dir = os.path.join(analysis_run_dir, config['trajectory_analysis_dir_name'])
    contact_map_analysis_output_dir = os.path.join(analysis_run_dir, config['contact_map_analysis_dir_name'])
    secondary_structure_analysis_output_dir = os.path.join(analysis_run_dir, config['secondary_structure_analysis_dir_name'])
    dielectric_analysis_output_dir = os.path.join(analysis_run_dir, config['dielectric_analysis_dir_name'])
    
    prepare_directory(cleaned_pdb_dir, "PDB Cleaning", config['workflow_control']['run_cleaning'])
    prepare_directory(scwrl_output_dir, "SCWRL Sidechain Refinement", config['workflow_control']['run_scwrl'])
    prepare_directory(cavity_analysis_output_dir, "Cavity Analysis", config['workflow_control']['run_cavity_analysis'])
    prepare_directory(interaction_analysis_output_dir, "Interaction Analysis", config['workflow_control']['run_interaction_analysis'])
    prepare_directory(dynamic_interaction_output_dir, "Dynamic Interaction Analysis", config['workflow_control']['run_dynamic_interaction_analysis'])
    prepare_directory(trajectory_analysis_output_dir, "Trajectory Analysis", config['workflow_control']['run_trajectory_analysis'])
    prepare_directory(contact_map_analysis_output_dir, "Contact Map Analysis", config['workflow_control']['run_contact_map_analysis'])
    prepare_directory(secondary_structure_analysis_output_dir, "Secondary Structure Analysis", config['workflow_control']['run_secondary_structure_analysis'])
    prepare_directory(dielectric_analysis_output_dir, "Dielectric Analysis", config['workflow_control']['run_dielectric_analysis'])

    # --- Execute Workflow Steps ---

    if config['workflow_control']['run_cleaning']:
        logging.info("--- Step 1: Cleaning PDB Files ---")
        run_batch_cleaning(config['pdb_input_directory'], cleaned_pdb_dir, config['pdb_prefix'], config['remove_chain_id'], config['cleaning_analysis'].get('parallel_jobs', cpu_count()))
    else: logging.info("--- Skipping Step 1: Cleaning PDB Files ---")

    if config['workflow_control']['run_scwrl']:
        logging.info("--- Step 2: Refining Sidechains with SCWRL ---")
        run_batch_scwrl(cleaned_pdb_dir, scwrl_output_dir, config['scwrl_executable'], config['pdb_prefix'], '_cleaned.pdb', config['scwrl_analysis'].get('parallel_jobs', cpu_count()))
    else: logging.info("--- Skipping Step 2: Refining Sidechains with SCWRL ---")

    if config['workflow_control']['run_secondary_structure_analysis']:
        logging.info("--- Step 3: Secondary Structure Analysis (PROSS) ---")
        run_secondary_structure_analysis(config)

        # After running PROSS, analyze the dynamics and generate LLM summary
        secondary_structure_results_dir = os.path.join(analysis_run_dir, config['secondary_structure_analysis_dir_name'])

        logging.info("--- Analyzing Secondary Structure Dynamics ---")
        analyze_secondary_structure_dynamics(secondary_structure_results_dir, secondary_structure_results_dir)

        logging.info("--- Generating LLM Summary for Secondary Structure ---")
        llm_summary_output_path = os.path.join(secondary_structure_results_dir, 'llm_summary.json')
        generate_llm_summary(secondary_structure_results_dir, llm_summary_output_path)

    else: logging.info("--- Skipping Step 3: Secondary Structure Analysis (PROSS) ---")

    if config['workflow_control']['run_dielectric_analysis']:
        logging.info("--- Step 4: Dielectric Analysis ---")
        dielectric_config = {
            'prot_dielectric_executable': config['prot_dielectric_executable'],
            'pdb_input_directory': scwrl_output_dir, # Assuming dielectric analysis runs on scwrl-refined PDBs
            'dielectric_analysis_output_dir': dielectric_analysis_output_dir,
            'pdb_prefix': config['pdb_prefix'],
            'pdb_suffix': '_cleaned_scwrl.pdb', # Assuming dielectric analysis runs on scwrl-refined PDBs
            'dielectric_analysis': config['dielectric_analysis'] # Pass the dielectric_analysis parameters
        }
        run_dielectric_analysis(dielectric_config)
    else: logging.info("--- Skipping Step 4: Dielectric Analysis ---")

    if config['workflow_control']['run_dielectric_summary']:
        logging.info("--- Step 4b: Summarizing Dielectric Analysis ---")
        summary_config = {
            'dielectric_analysis_output_dir': dielectric_analysis_output_dir,
            'dielectric_analysis': config['dielectric_analysis']
        }
        summarize_dielectrics(summary_config)
    else: logging.info("--- Skipping Step 4b: Summarizing Dielectric Analysis ---")

    if config['workflow_control']['run_cavity_analysis']:
        logging.info("--- Step 6: Cavity Analysis ---")
        cavity_config = config['cavity_analysis'].copy()
        cavity_config.update({
            'pdb_directory': scwrl_output_dir,
            'align_ref_pdb': os.path.join(scwrl_output_dir, config['align_ref_pdb']),
            'pdb_prefix': config['pdb_prefix'],
            'pdb_suffix': '_cleaned_scwrl.pdb',
            'output_root_directory': cavity_analysis_output_dir,
            'run_prefix': "",
            'prepare_script': config['prepare_script'],
            'autosite_exec': config['autosite_exec'],
            'pythonsh_executable': config['pythonsh_executable']
        })
        run_cavity_detection(cavity_config)
        enrich_cavity_data(cavity_config)
        track_cavities(cavity_config)
        stitch_tracks(cavity_config)
        analyze_and_plot_tracks(cavity_config)
        detect_events(cavity_config)
    else: logging.info("--- Skipping Step 4: Cavity Analysis ---")

    if config['workflow_control']['run_interaction_analysis']:
        logging.info("--- Step 7: Interaction Analysis ---")
        interaction_config = config['interaction_analysis'].copy()
        interaction_config['pdb_directory'] = scwrl_output_dir
        interaction_config['output_file'] = interaction_analysis_output_dir
        interaction_config['interaction_params'] = config['interaction_analysis']
        run_interaction_analysis(interaction_config)
        if config['workflow_control']['run_dynamic_interaction_analysis']:
            logging.info("--- Step 7b: Dynamic Interaction Analysis ---")
            dynamic_config = config.get('dynamic_interaction_analysis', {}).copy()
            dynamic_config['input_directory'] = interaction_analysis_output_dir
            dynamic_config['output_file'] = os.path.join(dynamic_interaction_output_dir, 'dynamic_interaction_report.json')
            run_dynamic_interaction_analysis(dynamic_config)
        else: logging.info("--- Skipping Step 5b: Dynamic Interaction Analysis ---")
    else: logging.info("--- Skipping Step 5: Interaction Analysis ---")

    if config['workflow_control']['run_trajectory_analysis']:
        logging.info("--- Step 8: Trajectory Analysis (RMSD) ---")
        trajectory_config = config['trajectory_analysis'].copy()
        trajectory_config.update({
            'pdb_directory': scwrl_output_dir,
            'pdb_prefix': config['pdb_prefix'],
            'output_file': os.path.join(trajectory_analysis_output_dir, 'trajectory_analysis_results'),
            'plots_output_dir': os.path.join(trajectory_analysis_output_dir, config['trajectory_analysis']['plots_subdir_name']),
            'data_output_dir': os.path.join(trajectory_analysis_output_dir, config['trajectory_analysis']['data_subdir_name']),
            'summary_output_dir': os.path.join(trajectory_analysis_output_dir, config['trajectory_analysis']['summary_subdir_name'])
        })
        run_trajectory_analysis(trajectory_config)
    else: logging.info("--- Skipping Step 6: Trajectory Analysis (RMSD) ---")

    if config['workflow_control']['run_contact_map_analysis']:
        logging.info("--- Step 9: Contact Map Analysis ---")
        contact_map_config = config['contact_map_analysis'].copy()
        contact_map_config.update({
            'pdb_directory': scwrl_output_dir,
            'pdb_prefix': config['pdb_prefix'],
            'pdb_suffix': '_cleaned_scwrl.pdb',
            'output_directory': contact_map_analysis_output_dir
        })
        run_contact_map_analysis(contact_map_config)
        if config['workflow_control']['run_contact_map_summary']:
            logging.info("--- Step 9b: Summarizing Contact Dynamics ---")
            summarize_contact_dynamics(config)
    else: logging.info("--- Skipping Step 7: Contact Map Analysis ---")

    logging.info("--- Workflow Complete ---")

if __name__ == '__main__':
    main()
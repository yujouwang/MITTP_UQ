
from pathlib import Path
import logging
import sys
import time

from src.uq import UqDriver
from src.job_manager import LocalManager, EngagingManager
from src.java_manager import JavaUqBepuStageRun
from src.rf_manager import RfManagerBepuRemote
from src.config import read_config_from_yaml, parse_sample_list


# Configure the logger
logging.basicConfig(
    level=logging.DEBUG,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S',
    handlers=[ logging.FileHandler('app.log'),
        logging.StreamHandler()
    ]
)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python driver_uq.py path/to/config.yaml")
        sys.exit(1)
    CONFIG_PATH = sys.argv[1]

    config = read_config_from_yaml(CONFIG_PATH)
    if config['rf'].get('ils_norm') is not None:
        raise ValueError('MITTP_UQ_5_Paciorek_NormL0 replaces ils_norm with domain_norm')
    stage = config.get("execution", {}).get("stop_after", "simulation")
    if stage != "simulation":
        from src.partial import run_partial
        run_partial(config, CONFIG_PATH, stage)
        sys.exit(0)

    SAMPLE_LIST = parse_sample_list(config['rf']['sample_list'])
    path_config = {
        'root':config['path']['root'],
        'base_sim_filepath':config['path']['base_sim_filepath'],
        'bepu_input_path':config['path']['bepu_input_path'],
        'ils_filepath':config['path']['ils_filepath']
    }

    # Set up job manager
    job_manager = EngagingManager(
        slurm_filepath = config['job']['slurm_filepath'],  
        partition=config['job']['partition'],
        time_for_nodes=config['job']['time_for_nodes'],
        n_nodes=config['job']['n_nodes'],
        n_cores=config['job']['n_cores'],
        interactive_mode = config['job']['interactive_mode'], 
        rerun = config['job']['rerun']
    )

    java_manager = JavaUqBepuStageRun(
        java_filepath = config['java']['java_filepath'],
        java_keywords = config['java']['java_keywords'],
    )

    rf_manager = RfManagerBepuRemote(
        root = config['path']['root'],
        de_folderpath =config['path']['de_folderpath'],
        ils_filepath=config['path']['ils_filepath'],
        target_quantity = config['rf']['target_quantity'],
        k_l0 =config['rf']['k_l0'],
        s_2 = config['rf']['s_2'],
        n_trunc = config['rf']['n_trunc'],
        n_modes = config['rf']['n_modes'],
        save_every_rf = config['rf']['save_every_rf'],
        model_error_on = config['rf']['model_error_on'],
        disc_error_on = config['rf']['disc_error_on'],
        grf_script = config['rf'].get('grf_script', 'grf_remote.py'),
        domain_norm = config['rf'].get('domain_norm', {}),
        cov_form = config['rf'].get('cov_form', 'paciorek')
    )
    uq = UqDriver(
        path_config = path_config,
        rf_manager = rf_manager,
        job_manager = job_manager, 
        java_manager = java_manager

    )

    uq.setup()
    uq.copy_config(CONFIG_PATH)


    for sample_id in SAMPLE_LIST:
        uq.init_sample_folder(sample_id, folder_suffix=None)
        uq.prepare_sample_files(sample_id)
        uq.run_sample(sample_id)
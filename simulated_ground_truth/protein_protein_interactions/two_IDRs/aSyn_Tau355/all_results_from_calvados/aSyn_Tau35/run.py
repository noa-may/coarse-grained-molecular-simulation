from CALVADOS.calvados import sim
from argparse import ArgumentParser

if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument('--path',nargs='?', default='.', const='.', type=str)
    parser.add_argument('--config',nargs='?', default='config.yaml', const='config.yaml', type=str)
    parser.add_argument('--components',nargs='?', default='components.yaml', const='components.yaml', type=str)

    args = parser.parse_args()

    path = args.path
    fconfig = args.config
    fcomponents = args.components

    sim.run(path=path,fconfig=fconfig,fcomponents=fcomponents)

from CALVADOS.calvados.analysis import calc_com_traj, calc_contact_map

chainid_dict = dict(aSyn = 0, Tau35 = 1)
calc_com_traj(path="/Users/joyceyu/Documents/CHEM279 - Quantum Comp Chem/chem279_final_project/grp-group2/simulated_ground_truth/CALVADOS/examples/two_IDR/aSyn_Tau35",sysname="aSyn_Tau35",output_path="data",residues_file="/Users/joyceyu/Documents/CHEM279 - Quantum Comp Chem/chem279_final_project/grp-group2/simulated_ground_truth/CALVADOS/examples/two_IDR/input/residues_CALVADOS2.csv",chainid_dict=chainid_dict,start=10)
calc_contact_map(path="/Users/joyceyu/Documents/CHEM279 - Quantum Comp Chem/chem279_final_project/grp-group2/simulated_ground_truth/CALVADOS/examples/two_IDR/aSyn_Tau35",sysname="aSyn_Tau35",output_path="data",chainid_dict=chainid_dict)

from infomap import Infomap

def calculate_infomap(prot_found, rand_seed, num_trials):
    infomap_dt = Infomap(clu= True, seed=rand_seed, ftree = True, num_trials = num_trials)
    for prot_int in range(prot_found.shape[0]):
        prot_a = int(prot_found.iloc[prot_int,0])
        prot_b = int(prot_found.iloc[prot_int,1])
        infomap_dt.add_link(prot_a, prot_b)
    infomap_dt.run()
    infomap_cluster = [[node.node_id,node.module_id] for node in infomap_dt.nodes]
    return infomap_cluster

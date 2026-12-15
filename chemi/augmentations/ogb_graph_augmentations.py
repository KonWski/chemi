from torch_geometric.transforms import BaseTransform
import torch
import numpy as np
from chemi.params import ogb_graph_augmentation_params
from ogb.utils.features import allowable_features


NODE_MASK_VALUES = torch.tensor([
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1
    ]).float()

EDGE_MASK_VALUES = torch.tensor([
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1, 
    len(allowable_features['possible_atomic_num_list']) - 1
    ]).float()


class OgbGraphAugmentation(BaseTransform):
    '''sets the atom/bond features to the ogb's last index from allowable_features
    representing 'misc' or 'possible' values
    '''

    def __init__(self, params: ogb_graph_augmentation_params):
        self.prob_mask_node_features = params.prob_mask_node_features
        self.mask_node_share = params.mask_node_share
        self.prob_mask_edge_features = params.prob_mask_edge_features
        self.mask_edge_share = params.mask_edge_share


    def forward(self, data):

        data = data.clone()
        data.x = data.x.float()
        data.edge_attr = data.edge_attr.float()

        if self.prob_mask_node_features > 0 and np.random.uniform(0, 1) <= self.prob_mask_node_features:
            data = self.mask_node_features(data)

        if self.prob_mask_edge_features > 0 and np.random.uniform(0, 1) <= self.prob_mask_edge_features:
            data = self.mask_edge_features(data)

        return data


    def mask_node_features(self, data):
        n_nodes = data.x.shape[0]
        n_nodes_masked = round(n_nodes * self.mask_node_share)
        node_indices_masked = torch.randperm(n_nodes)[:n_nodes_masked]

        mask = NODE_MASK_VALUES.to(data.x.device)
        data.x[node_indices_masked] = mask

        return data
    

    def mask_edge_features(self, data):
        n_edges = data.edge_attr.shape[0] // 2
        n_edges_masked = round(n_edges * self.mask_edge_share)

        edges = torch.randperm(n_edges, device=data.edge_attr.device)[:n_edges_masked]
        edge_indices_masked = torch.cat([2 * edges, 2 * edges + 1])
        
        mask = EDGE_MASK_VALUES.to(data.edge_attr.device)
        data.edge_attr[edge_indices_masked] = mask

        return data
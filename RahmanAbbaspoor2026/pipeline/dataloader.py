"""Dataset wrapper for the time-normalised IMU epochs."""

import torch
from torch.utils.data import Dataset

class IMUDataset(Dataset):
    """Custom Dataset for IMU time series data"""
    def __init__(self, sequences, labels):
        self.sequences = torch.FloatTensor(sequences)
        self.labels = self.labels = torch.tensor(labels, dtype=torch.long)
    
    def __len__(self):
        return len(self.sequences)
    
    def __getitem__(self, idx):
        return self.sequences[idx], self.labels[idx]
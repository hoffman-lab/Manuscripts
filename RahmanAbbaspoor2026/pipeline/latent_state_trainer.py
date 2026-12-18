"""
Training LSTM for the single model behind Figure 3D and Figure 4.

"""
import os
import sys
from pathlib import Path

import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler, LabelEncoder

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config as C

from dataloader import IMUDataset
from model import LSTMClassifier

class IMUTimeSeriesPredictorPyTorch:
    def __init__(self, sequence_length=100, device=None):
        self.sequence_length = sequence_length
        self.scaler = StandardScaler()
        self.label_encoder = LabelEncoder()
        self.model = None
        
        if device is None:
            self.device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        else:
            self.device = device
        
        print(f"Using device: {self.device}")
    
    def create_sequences_with_metadata(self, imu_data, labels, summary_df, sequence_length):
        """Create fixed-length sequences from variable-length time series with complete metadata tracking"""
        X, y, metadata_list = [], [], []
        lower_seq = 0
        
        print(f"Summary DataFrame columns: {list(summary_df.columns)}")
        print(f"Creating sequences for {len(imu_data)} IMU samples")
        
        for i, ts in enumerate(imu_data):
            # Column 0 is the timestamp; the six IMU channels follow.
            ts_data = ts[:, 1:] if ts.shape[1] > 6 else ts
            
            current_meta = summary_df.iloc[i].to_dict()
            current_label = labels.iloc[i] if isinstance(labels, pd.Series) else labels[i]
            
            current_meta['original_sequence_length'] = len(ts_data)
            current_meta['original_sample_index'] = i
            
            if len(ts_data) <= sequence_length:
                padded = np.zeros((sequence_length, ts_data.shape[1]))
                padded[:len(ts_data)] = ts_data
                X.append(padded)
                y.append(current_label)
                
                sequence_meta = current_meta.copy()
                sequence_meta['sequence_type'] = 'padded'
                sequence_meta['padding_length'] = sequence_length - len(ts_data)
                sequence_meta['sequence_start_idx'] = 0
                sequence_meta['sequence_end_idx'] = len(ts_data)
                metadata_list.append(sequence_meta)
                lower_seq += 1
            else:
                raise ValueError(
                    f"trial {i} has {len(ts_data)} samples, more than "
                    f"sequence_length={sequence_length}. Trials are warped to a "
                    f"fixed length upstream, so this means WARP_LEN was raised "
                    f"above SEQ_LEN.")
        
        print(f"Created {len(X)} sequences from {len(imu_data)} samples")
        print(f"Padded to length: {lower_seq}")
        print(f"Sample metadata keys: {list(metadata_list[0].keys()) if metadata_list else 'None'}")
        
        return np.array(X), np.array(y), metadata_list

    def split_sessions_odd_even(self, imu_all, summary_all, session_column='Date'):
        """Split sessions into odd and even based on session IDs"""
        unique_sessions = summary_all[session_column].unique()
        print(f"Unique sessions: {unique_sessions}")
        
        session_indices = {session: i for i, session in enumerate(sorted(unique_sessions))}
        
        odd_sessions = []
        even_sessions = []
        
        for session in unique_sessions:
            session_idx = session_indices[session]
            if session_idx % 2 != 0:
                even_sessions.append(session)
            else:
                odd_sessions.append(session)
        
        print(f"Odd sessions (for training): {odd_sessions}")
        print(f"Even sessions (for validation): {even_sessions}")
        
        train_mask = summary_all[session_column].isin(odd_sessions)
        val_mask = summary_all[session_column].isin(even_sessions)
        
        train_imu = [imu_all[i] for i in range(len(imu_all)) if train_mask.iloc[i]]
        val_imu = [imu_all[i] for i in range(len(imu_all)) if val_mask.iloc[i]]
        
        train_summary = summary_all[train_mask].reset_index(drop=True)
        val_summary = summary_all[val_mask].reset_index(drop=True)
        
        print(f"Training samples: {len(train_imu)}, Validation samples: {len(val_imu)}")
        
        return train_imu, val_imu, train_summary, val_summary

    def train_with_session_split(self, imu_all, summary_all, target_column='TouchedStimPos', 
                                session_column='Date', epochs=50, batch_size=32, 
                                learning_rate=0.001, hidden_size=128, num_layers=2):
        """Train the LSTM model with odd/even session split"""
        
        print(f"Training with target: {target_column}")
        print(f"Session column: {session_column}")
        print(f"Available columns in summary_all: {list(summary_all.columns)}")
        
        train_imu, val_imu, train_summary, val_summary = self.split_sessions_odd_even(
            imu_all, summary_all, session_column
        )
        
        self.train_summary_original = train_summary.copy()
        self.val_summary_original = val_summary.copy()
        
        X_train, y_train, train_meta = self.create_sequences_with_metadata(
            train_imu, train_summary[target_column], train_summary, self.sequence_length
        )
        X_val, y_val, val_meta = self.create_sequences_with_metadata(
            val_imu, val_summary[target_column], val_summary, self.sequence_length
        )
        
        self.train_metadata = train_meta
        self.val_metadata = val_meta
        
        n_samples_train, n_timesteps, n_features = X_train.shape
        X_train_reshaped = X_train.reshape(-1, n_features)
        X_train_scaled = self.scaler.fit_transform(X_train_reshaped)
        X_train = X_train_scaled.reshape(n_samples_train, n_timesteps, n_features)
        
        n_samples_val = X_val.shape[0]
        X_val_reshaped = X_val.reshape(-1, n_features)
        X_val_scaled = self.scaler.transform(X_val_reshaped)
        X_val = X_val_scaled.reshape(n_samples_val, n_timesteps, n_features)
        
        y_train_encoded = self.label_encoder.fit_transform(y_train)
        y_val_encoded = self.label_encoder.transform(y_val)
        
        print(f"Training data shape: {X_train.shape}")
        print(f"Validation data shape: {X_val.shape}")
        print(f"Target classes: {self.label_encoder.classes_}")
        print(f"Target distribution in training: {np.bincount(y_train_encoded)}")
        print(f"Target distribution in validation: {np.bincount(y_val_encoded)}")
        
        train_dataset = IMUDataset(X_train, y_train_encoded)
        val_dataset = IMUDataset(X_val, y_val_encoded)
        
        train_loader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
        val_loader = DataLoader(val_dataset, batch_size=batch_size, shuffle=False)
        
        input_size = X_train.shape[2]
        num_classes = len(np.unique(y_train_encoded))
        
        self.model = LSTMClassifier(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            num_classes=num_classes
        ).to(self.device)
        
        criterion = nn.CrossEntropyLoss()
        optimizer = optim.Adam(self.model.parameters(), lr=learning_rate)
        scheduler = optim.lr_scheduler.StepLR(optimizer, step_size=20, gamma=0.5)
        
        train_losses = []
        train_accuracies = []
        val_losses = []
        val_accuracies = []
        
        for epoch in range(epochs):
            self.model.train()
            total_train_loss = 0
            correct_train = 0
            total_train = 0
            
            for batch_X, batch_y in train_loader:
                batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)
                
                optimizer.zero_grad()
                outputs = self.model(batch_X)
                loss = criterion(outputs, batch_y)
                loss.backward()
                optimizer.step()
                
                total_train_loss += loss.item()
                _, predicted = torch.max(outputs.data, 1)
                total_train += batch_y.size(0)
                correct_train += (predicted == batch_y).sum().item()
            
            self.model.eval()
            total_val_loss = 0
            correct_val = 0
            total_val = 0
            
            with torch.no_grad():
                for batch_X, batch_y in val_loader:
                    batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)
                    outputs = self.model(batch_X)
                    loss = criterion(outputs, batch_y)
                    
                    total_val_loss += loss.item()
                    _, predicted = torch.max(outputs.data, 1)
                    total_val += batch_y.size(0)
                    correct_val += (predicted == batch_y).sum().item()
            
            train_loss = total_train_loss / len(train_loader)
            train_acc = correct_train / total_train
            val_loss = total_val_loss / len(val_loader)
            val_acc = correct_val / total_val
            
            train_losses.append(train_loss)
            train_accuracies.append(train_acc)
            val_losses.append(val_loss)
            val_accuracies.append(val_acc)
            
            scheduler.step()
            
            if (epoch + 1) % 10 == 0:
                print(f'Epoch [{epoch+1}/{epochs}], '
                      f'Train Loss: {train_loss:.4f}, Train Acc: {train_acc:.4f}, '
                      f'Val Loss: {val_loss:.4f}, Val Acc: {val_acc:.4f}')
        
        self.val_dataset = val_dataset
        
        history = {
            'train_loss': train_losses,
            'train_accuracy': train_accuracies,
            'val_loss': val_losses,
            'val_accuracy': val_accuracies
        }
        
        return history

    def extract_hidden_states(self, batch_size=32):
        """Extract hidden state activations from validation data with complete metadata"""
        if self.model is None:
            raise ValueError("Model not trained yet. Call train_with_session_split first.")
        
        if not hasattr(self, 'val_dataset'):
            raise ValueError("No validation data available. Train with session split first.")
        
        self.model.eval()
        val_loader = DataLoader(self.val_dataset, batch_size=batch_size, shuffle=False)
        
        all_hidden_states = []
        all_final_hidden = []
        all_cell_states = []
        all_predictions = []
        all_true_labels = []
        
        with torch.no_grad():
            for batch_X, batch_y in val_loader:
                batch_X = batch_X.to(self.device)
                
                outputs, lstm_out, (hn, cn) = self.model(batch_X, return_hidden=True)
                
                all_hidden_states.append(lstm_out.cpu().numpy())  # [batch, seq, hidden]
                all_final_hidden.append(hn.cpu().numpy())  # [layers, batch, hidden]
                all_cell_states.append(cn.cpu().numpy())  # [layers, batch, hidden]
                all_predictions.append(outputs.cpu().numpy())
                all_true_labels.append(batch_y.cpu().numpy())
        
        hidden_states = np.concatenate(all_hidden_states, axis=0)
        final_hidden = np.concatenate(all_final_hidden, axis=1)  # [layers, all_samples, hidden]
        cell_states = np.concatenate(all_cell_states, axis=1)
        predictions = np.concatenate(all_predictions, axis=0)
        true_labels = np.concatenate(all_true_labels, axis=0)
        
        print(f"Hidden states shape: {hidden_states.shape}")
        print(f"Final hidden shape: {final_hidden.shape}")
        print(f"Cell states shape: {cell_states.shape}")
        print(f"Number of metadata entries: {len(self.val_metadata)}")
        
        assert len(self.val_metadata) == len(hidden_states), \
            f"Metadata length {len(self.val_metadata)} doesn't match hidden states {len(hidden_states)}"
        
        return {
            'hidden_states': hidden_states,  # All timesteps [n_samples, seq_len, hidden_dim]
            'final_hidden': final_hidden,    # Final hidden state [layers, n_samples, hidden_dim]
            'cell_states': cell_states,      # Final cell state [layers, n_samples, hidden_dim]
            'predictions': predictions,      # Model predictions [n_samples, n_classes]
            'true_labels': true_labels,      # True labels [n_samples]
            'metadata': self.val_metadata,   # Complete metadata list [n_samples] with all original columns
            'label_encoder': self.label_encoder  # For decoding labels
        }

    def get_metadata_dataframe(self, hidden_results):
        """Convert metadata list to DataFrame for easier analysis"""
        metadata_df = pd.DataFrame(hidden_results['metadata'])
        
        decoded_labels = hidden_results['label_encoder'].inverse_transform(hidden_results['true_labels'])
        predicted_labels = hidden_results['label_encoder'].inverse_transform(
            np.argmax(hidden_results['predictions'], axis=1)
        )
        
        metadata_df['predicted_label'] = predicted_labels
        metadata_df['true_label_encoded'] = hidden_results['true_labels']
        metadata_df['true_label_decoded'] = decoded_labels
        metadata_df['prediction_confidence'] = np.max(hidden_results['predictions'], axis=1)
        metadata_df['correct_prediction'] = (predicted_labels == decoded_labels)
        
        metadata_df['hidden_state_index'] = range(len(metadata_df))
        
        print(f"Metadata DataFrame shape: {metadata_df.shape}")
        print(f"Metadata DataFrame columns: {list(metadata_df.columns)}")
        
        return metadata_df

    def analyze_hidden_states_by_variables(self, hidden_results, groupby_vars=['TouchedStimPos']):
        """Analyze hidden states grouped by any combination of metadata variables"""
        metadata_df = self.get_metadata_dataframe(hidden_results)
        hidden_states = hidden_results['hidden_states']
        
        print(f"\nAnalyzing hidden states grouped by: {groupby_vars}")
        
        grouped = metadata_df.groupby(groupby_vars)
        
        analysis_results = {}
        
        for group_key, group_df in grouped:
            group_name = group_key if isinstance(group_key, str) else '_'.join(map(str, group_key))
            
            indices = group_df['hidden_state_index'].values
            group_hidden_states = hidden_states[indices]
            
            mean_hidden = np.mean(group_hidden_states, axis=0)  # [seq_len, hidden_dim]
            std_hidden = np.std(group_hidden_states, axis=0)
            
            accuracy = group_df['correct_prediction'].mean()
            
            analysis_results[group_name] = {
                'n_samples': len(group_df),
                'mean_hidden_states': mean_hidden,
                'std_hidden_states': std_hidden,
                'accuracy': accuracy,
                'metadata': group_df,
                'hidden_states': group_hidden_states
            }
            
            print(f"\n{group_name}:")
            print(f"  Samples: {len(group_df)}")
            print(f"  Accuracy: {accuracy:.3f}")
            print(f"  Mean hidden state shape: {mean_hidden.shape}")
            
            print(f"  Sample metadata variables:")
            for var in groupby_vars:
                if var in group_df.columns:
                    unique_vals = group_df[var].unique()
                    print(f"    {var}: {unique_vals}")
        
        return analysis_results

    def save_hidden_states_with_metadata(self, hidden_results, save_path=None):
        """
        Save hidden states and complete metadata.

        Writes under `outputs/latent_full/` by default, alongside the other
        full-size training artefacts (`outputs/decoding_full/`), rather than
        into the current working directory. `03_reduce_outputs.py` reduces
        these to `outputs/latent/`, which is what the notebooks read. Pass
        `save_path` to override the prefix.
        """
        import pickle

        if save_path is None:
            C.LATENT_FULL.mkdir(parents=True, exist_ok=True)
            save_path = str(C.LATENT_FULL / "hidden_states_analysis")

        np.save(f'{save_path}_hidden_states.npy', hidden_results['hidden_states'])
        np.save(f'{save_path}_final_hidden.npy', hidden_results['final_hidden'])
        np.save(f'{save_path}_cell_states.npy', hidden_results['cell_states'])
        np.save(f'{save_path}_predictions.npy', hidden_results['predictions'])
        np.save(f'{save_path}_true_labels.npy', hidden_results['true_labels'])

        metadata_df = self.get_metadata_dataframe(hidden_results)
        metadata_df.to_csv(f'{save_path}_metadata.csv', index=False)

        with open(f'{save_path}_complete.pkl', 'wb') as f:
            pickle.dump(hidden_results, f)

        print(f"Saved hidden states and metadata to {save_path}_*")
        print(f"Metadata columns saved: {list(metadata_df.columns)}")


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

SEED = 0
SEQ_LEN = 256             # what the trainer pads up to
WARP_LEN = 255            # what each epoch is interpolated to; see above
EPOCHS = 100
BATCH_SIZE = 32           # training batch; see the note above
EXTRACT_BATCH_SIZE = 128  # extraction only; no effect on the fit
TARGET = "TouchedStimPos"
SESSION_COL = "session_id"


def load_all_animals(warp_len=WARP_LEN):
    """
    Every trial, both animals, warped to `warp_len` samples.

    Deliberately one sample short of SEQ_LEN -- the trainer zero-pads the
    difference. See the note above.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import common as K

    # The odd/even session split needs `session_id`, which summary_all_<animal>.csv
    # carries.
    return K.load_warped_imu(target_length=warp_len)


def main(seed=SEED, deterministic=False):
    torch.manual_seed(seed)
    np.random.seed(seed)
    torch.cuda.manual_seed_all(seed)

    if deterministic:

        os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False
        torch.use_deterministic_algorithms(True, warn_only=True)


    print("=" * 72)
    print("Latent states: train on alternating sessions, read out on held-out")
    print("=" * 72)
    imu_all, summary_all = load_all_animals()
    print(f"  combined: {imu_all.shape}, {len(summary_all)} trials")
    print(f"  seed: {seed}")

    predictor = IMUTimeSeriesPredictorPyTorch(sequence_length=SEQ_LEN)
    history = predictor.train_with_session_split(
        imu_all, summary_all, target_column=TARGET, session_column=SESSION_COL,
        epochs=EPOCHS, batch_size=BATCH_SIZE, learning_rate=0.001)
    print(f"\n  final held-out accuracy: {history['val_accuracy'][-1]:.4f}")

    hidden = predictor.extract_hidden_states(batch_size=EXTRACT_BATCH_SIZE)
    predictor.save_hidden_states_with_metadata(hidden)


if __name__ == "__main__":
    main()
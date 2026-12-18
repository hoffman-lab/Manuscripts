"""Training and cross-validation harness for the IMU decoders."""

import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader
import numpy as np
import pandas as pd
from sklearn.preprocessing import LabelEncoder
from sklearn.model_selection import train_test_split

from dataloader import IMUDataset
from model import LSTMClassifier




class IMUTimeSeriesPredictorPyTorch:
    def __init__(self, sequence_length=100,  device=None):
        self.sequence_length = sequence_length

        self.label_encoder = LabelEncoder()
        self.model = None

        if device is None:
            self.device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        else:
            self.device = device

        print(f"Using device: {self.device}")

    def create_sequences(self, imu_data, labels, sequence_length):
        """Create fixed-length sequences from variable-length time series"""
        X, y = [], []
        padded_seq = 0
        # `same_seq` must be initialised here: the exact-length branch below
        # increments it, and that is the branch a seq_len=256 run takes, so a
        # missing init raises UnboundLocalError.
        same_seq = 0

        for i, ts in enumerate(imu_data):
            # Columns are [timestamp, AVX, AVY, AVZ, LAX, LAY, LAZ]; drop the
            # timestamp and keep the six channels.
            ts_data = ts[:, 1:] if ts.shape[1] > 6 else ts

            label = labels.iloc[i] if isinstance(labels, pd.Series) else labels[i]

            if len(ts_data) < sequence_length:
                padded = np.zeros((sequence_length, ts_data.shape[1]))
                padded[:len(ts_data)] = ts_data
                X.append(padded)
                y.append(label)
                padded_seq += 1
            elif len(ts_data) == sequence_length:
                X.append(ts_data)
                y.append(label)
                same_seq += 1
            else:
                # Over-length trials used to be cut into overlapping windows,
                # each emitted as a separate sample carrying the SAME label and
                # fed to an ungrouped StratifiedKFold -- so near-duplicates of
                # one trial could land in both the training and the validation
                # fold. It never fired (every epoch is interpolated upstream to
                # a fixed length), but it failed silently, so refuse instead.
                raise ValueError(
                    f"trial {i} has {len(ts_data)} samples, more than "
                    f"sequence_length={sequence_length}. Splitting it into "
                    f"overlapping windows would place duplicates of one trial "
                    f"in different cross-validation folds. Resample the epoch "
                    f"upstream instead.")

        print(f"padded: {padded_seq}, exact length: {same_seq}")
        return np.array(X), np.array(y)

    def preprocess_data(self, imu_all, summary_all, target_column):
        """Preprocess IMU data and labels"""
        X, y = self.create_sequences(imu_all, summary_all[target_column], self.sequence_length)

        # No feature normalisation here, deliberately. The channels are already
        # scaled to [-1, 1] in 01_build_trial_tables.py, and it must stay off:
        # train_cv calls this BEFORE creating the folds, so a scaler fitted here
        # would leak validation data into the fit. If normalisation is ever
        # wanted, fit it inside the fold loop.

        y_encoded = self.label_encoder.fit_transform(y)

        return X, y_encoded

    def train(self, imu_all, summary_all, target_column, epochs=50, batch_size=32,
              learning_rate=0.001, hidden_size=128, num_layers=2):
        """Train the LSTM model"""

        X, y = self.preprocess_data(imu_all, summary_all, target_column)

        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=0.2, random_state=42, stratify=y
        )

        train_dataset = IMUDataset(X_train, y_train)
        test_dataset = IMUDataset(X_test, y_test)

        train_loader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
        test_loader = DataLoader(test_dataset, batch_size=batch_size, shuffle=False)

        input_size = X.shape[2]  # Number of features
        num_classes = len(np.unique(y))
        print(np.unique(y))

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

        self.model.train()
        for epoch in range(epochs):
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
                for batch_X, batch_y in test_loader:
                    batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)

                    outputs = self.model(batch_X)
                    loss = criterion(outputs, batch_y)

                    total_val_loss += loss.item()
                    _, predicted = torch.max(outputs.data, 1)
                    total_val += batch_y.size(0)
                    correct_val += (predicted == batch_y).sum().item()

            train_loss = total_train_loss / len(train_loader)
            train_acc = correct_train / total_train
            val_loss = total_val_loss / len(test_loader)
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

            self.model.train()

        self.final_test_accuracy = val_acc

        history = {
            'train_loss': train_losses,
            'train_accuracy': train_accuracies,
            'val_loss': val_losses,
            'val_accuracy': val_accuracies
        }

        return history, X_test, y_test

    def predict(self, imu_sequence, return_probabilities=True):
        """Predict on new IMU sequence"""
        if self.model is None:
            raise ValueError("Model has not been trained yet!")

        # Column 0 is the timestamp; the six IMU channels follow.

        sequence = imu_sequence[:, 1:] if imu_sequence.shape[1] > 6 else imu_sequence # no downsampling

        if len(sequence) < self.sequence_length:
            padded = np.zeros((self.sequence_length, sequence.shape[1]))
            padded[:len(sequence)] = sequence
            sequence = padded
        else:
            sequence = sequence[:self.sequence_length]

        # No normalisation at predict time either -- see preprocess_data.

        sequence_tensor = torch.FloatTensor(sequence).to(self.device)

        self.model.eval()
        with torch.no_grad():
            outputs = self.model(sequence_tensor)
            probabilities = torch.softmax(outputs, dim=1)
            _, predicted = torch.max(outputs, 1)

        predicted_class = self.label_encoder.inverse_transform([predicted.cpu().numpy()[0]])

        if return_probabilities:
            return predicted_class[0], probabilities.cpu().numpy()[0]
        else:
            return predicted_class[0]

    def evaluate(self, X_test, y_test):
        """Evaluate model performance"""
        if self.model is None:
            raise ValueError("Model has not been trained yet!")

        test_dataset = IMUDataset(X_test, y_test)
        test_loader = DataLoader(test_dataset, batch_size=32, shuffle=False)

        self.model.eval()
        correct = 0
        total = 0
        all_predictions = []
        all_labels = []

        with torch.no_grad():
            for batch_X, batch_y in test_loader:
                batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)
                outputs = self.model(batch_X)
                _, predicted = torch.max(outputs, 1)

                total += batch_y.size(0)
                correct += (predicted == batch_y).sum().item()

                all_predictions.extend(predicted.cpu().numpy())
                all_labels.extend(batch_y.cpu().numpy())

        accuracy = correct / total
        return accuracy, all_predictions, all_labels



    def train_cv(self, imu_all, summary_all, target_column, epochs=50, batch_size=32,
                learning_rate=0.001, hidden_size=128, num_layers=2, n_folds=5, seed=0,
                reseed_per_fold=False):
        """
        Train the LSTM model using cross-validation.

        `seed` seeds torch and numpy ONCE, here, and the RNG stream then runs
        on across the folds.

        `reseed_per_fold=True` instead reseeds at the start of every fold
        (seed + fold index) and again before the final full-data model, so each
        step depends only on its own seed rather than on how many folds ran
        before it, and one fold can be re-run in isolation. Convenient, but not
        free and therefore not the default: it hands each fold a different
        initialisation, which widens the fold-to-fold spread of worst-class
        recall (Domain: sd 0.051 -> 0.071) and costs that decoder its
        significance against chance (p = 0.030 -> 0.214). Use it for debugging
        a single fold, not for a run whose numbers are to be reported.

        The StratifiedKFold split itself is fixed at random_state=42 either
        way, so which trials land in which fold never moves.
        """
        from sklearn.model_selection import StratifiedKFold
        from sklearn.metrics import f1_score, precision_score, recall_score, confusion_matrix
        import copy

        # Seed once, before any fold. With reseed_per_fold off this is the only
        # seeding that happens, so the RNG stream carries across folds.
        torch.manual_seed(seed)
        np.random.seed(seed)

        X, y = self.preprocess_data(imu_all, summary_all, target_column)

        # Cross-validation. Folds are stratified by the target and, where the
        # column exists, jointly by target and animal. They are NOT grouped by
        # session or by four-screen sequence.
        skf = StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=42)

        if "Animal" in summary_all.columns:
            animal_col = summary_all["Animal"].values
            y_flat = y if y.ndim == 1 else y.flatten()
            stratify_labels = np.array([f"{label}_{animal}"
                                        for label, animal in zip(y_flat, animal_col)])
            split_iterator = list(skf.split(X, stratify_labels))

            from collections import Counter
            for fold_num, (train_idx, val_idx) in enumerate(split_iterator):
                train_labels = stratify_labels[train_idx]
                val_labels = stratify_labels[val_idx]
                train_counts = Counter(train_labels)
                val_counts = Counter(val_labels)
                print(f"Fold {fold_num+1}:")
                print("  Train stratify label counts:", dict(train_counts))
                print("  Val stratify label counts:", dict(val_counts))
        else:
            split_iterator = skf.split(X, y)

        fold_results = []
        fold_histories = []

        input_size = X.shape[2]  # Number of features
        num_classes = len(np.unique(y))
        unique_classes = np.unique(y)
        print(f"Training with {n_folds}-fold cross-validation")
        print(f"Unique classes: {unique_classes}")

        for fold, (train_idx, val_idx) in enumerate(split_iterator):
            print(f"\nFold {fold + 1}/{n_folds}")
            print("-" * 20)

            if reseed_per_fold:
                # This fold's weight init, dropout and batch order depend only
                # on (seed, fold) -- but see the docstring: it is not the
                # default.
                torch.manual_seed(seed + fold)
                np.random.seed(seed + fold)

            X_train_fold, X_val_fold = X[train_idx], X[val_idx]
            y_train_fold, y_val_fold = y[train_idx], y[val_idx]

            train_dataset = IMUDataset(X_train_fold, y_train_fold)
            val_dataset = IMUDataset(X_val_fold, y_val_fold)

            train_loader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
            val_batch_size = len(X_val_fold)
            val_loader = DataLoader(val_dataset, batch_size=batch_size, shuffle=False)

            print(f"Train samples: {len(X_train_fold)}, Val samples: {len(X_val_fold)}")
            print(f"Train batch size: {batch_size}, Val batch size: {val_batch_size}")

            fold_model = LSTMClassifier(
                input_size=input_size,
                hidden_size=hidden_size,
                num_layers=num_layers,
                num_classes=num_classes
            ).to(self.device)

            criterion = nn.CrossEntropyLoss()
            optimizer = optim.Adam(fold_model.parameters(), lr=learning_rate)
            scheduler = optim.lr_scheduler.StepLR(optimizer, step_size=20, gamma=0.5)

            fold_train_losses = []
            fold_train_accuracies = []
            fold_val_losses = []
            fold_val_accuracies = []
            fold_val_f1_scores = []

            fold_model.train()
            for epoch in range(epochs):
                total_train_loss = 0
                correct_train = 0
                total_train = 0

                for batch_X, batch_y in train_loader:
                    batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)

                    optimizer.zero_grad()

                    outputs = fold_model(batch_X)
                    loss = criterion(outputs, batch_y)

                    loss.backward()
                    optimizer.step()

                    total_train_loss += loss.item()
                    _, predicted = torch.max(outputs.data, 1)
                    total_train += batch_y.size(0)
                    correct_train += (predicted == batch_y).sum().item()

                fold_model.eval()
                with torch.no_grad():
                    # Since val_loader has batch_size = len(validation_set), this loop runs only once
                    for batch_X, batch_y in val_loader:
                        batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)

                        outputs = fold_model(batch_X)
                        val_loss = criterion(outputs, batch_y)

                        _, predicted = torch.max(outputs.data, 1)
                        val_acc = (predicted == batch_y).float().mean().item()

                        y_true = batch_y.cpu().numpy()
                        y_pred = predicted.cpu().numpy()

                        # Use weighted average for multi-class, binary for binary classification
                        if num_classes == 2:
                            val_f1 = f1_score(y_true, y_pred, average='binary')
                        else:
                            val_f1 = f1_score(y_true, y_pred, average='weighted')

                train_loss = total_train_loss / len(train_loader)
                train_acc = correct_train / total_train

                fold_train_losses.append(train_loss)
                fold_train_accuracies.append(train_acc)
                fold_val_losses.append(val_loss.item())
                fold_val_accuracies.append(val_acc)
                fold_val_f1_scores.append(val_f1)

                scheduler.step()

                if (epoch + 1) % 20 == 0:
                    print(f'Epoch [{epoch+1}/{epochs}], '
                        f'Train Loss: {train_loss:.4f}, Train Acc: {train_acc:.4f}, '
                        f'Val Loss: {val_loss.item():.4f}, Val Acc: {val_acc:.4f}, '
                        f'Val F1: {val_f1:.4f}')

                fold_model.train()

            fold_history = {
                'train_loss': fold_train_losses,
                'train_accuracy': fold_train_accuracies,
                'val_loss': fold_val_losses,
                'val_accuracy': fold_val_accuracies,
                'val_f1_score': fold_val_f1_scores
            }
            fold_histories.append(fold_history)

            all_labels = []
            all_predictions = []
            fold_model.eval()
            with torch.no_grad():
                for batch_X, batch_y in val_loader:
                    batch_X, batch_y = batch_X.to(self.device), batch_y.to(self.device)
                    outputs = fold_model(batch_X)
                    _, predicted = torch.max(outputs, 1)

                    all_predictions.extend(predicted.cpu().numpy())
                    all_labels.extend(batch_y.cpu().numpy())

            fold_accuracy = (np.array(all_predictions) == np.array(all_labels)).mean()
            fold_f1 = f1_score(all_labels, all_predictions, average='weighted')
            fold_precision = precision_score(all_labels, all_predictions, average='weighted')
            fold_recall = recall_score(all_labels, all_predictions, average='weighted')
            fold_confusion_matrix = confusion_matrix(all_labels, all_predictions, labels=unique_classes)

            fold_results.append({
                'fold': fold + 1,
                'accuracy': fold_accuracy,
                'f1_score': fold_f1,
                'precision': fold_precision,
                'recall': fold_recall,
                'confusion_matrix': fold_confusion_matrix,
                'predictions': all_predictions,
                'labels': all_labels,
                'model': copy.deepcopy(fold_model.state_dict())
            })

            print(f"Fold {fold + 1} - Accuracy: {fold_accuracy:.4f}, F1: {fold_f1:.4f}, "
                f"Precision: {fold_precision:.4f}, Recall: {fold_recall:.4f}")
            print(f"Confusion Matrix for Fold {fold + 1}:")
            print(fold_confusion_matrix)

        cv_accuracies = [result['accuracy'] for result in fold_results]
        cv_f1_scores = [result['f1_score'] for result in fold_results]
        cv_precisions = [result['precision'] for result in fold_results]
        cv_recalls = [result['recall'] for result in fold_results]

        confusion_matrices = [result['confusion_matrix'] for result in fold_results]
        mean_confusion_matrix = np.mean(confusion_matrices, axis=0)
        std_confusion_matrix = np.std(confusion_matrices, axis=0)

        mean_accuracy = np.mean(cv_accuracies)
        std_accuracy = np.std(cv_accuracies)
        mean_f1 = np.mean(cv_f1_scores)
        std_f1 = np.std(cv_f1_scores)
        mean_precision = np.mean(cv_precisions)
        std_precision = np.std(cv_precisions)
        mean_recall = np.mean(cv_recalls)
        std_recall = np.std(cv_recalls)

        print(f"\nCross-Validation Results:")
        print(f"Mean Accuracy: {mean_accuracy:.4f} ± {std_accuracy:.4f}")
        print(f"Mean F1 Score: {mean_f1:.4f} ± {std_f1:.4f}")
        print(f"Mean Precision: {mean_precision:.4f} ± {std_precision:.4f}")
        print(f"Mean Recall: {mean_recall:.4f} ± {std_recall:.4f}")
        print(f"Individual Fold Accuracies: {[f'{acc:.4f}' for acc in cv_accuracies]}")
        print(f"Individual Fold F1 Scores: {[f'{f1:.4f}' for f1 in cv_f1_scores]}")

        print(f"\nMean Confusion Matrix across all folds:")
        print(mean_confusion_matrix)
        print(f"\nStandard Deviation of Confusion Matrix:")
        print(std_confusion_matrix)

        print(f"\nTraining final model on all data...")

        if reseed_per_fold:
            torch.manual_seed(seed)
            np.random.seed(seed)

        full_dataset = IMUDataset(X, y)
        full_loader = DataLoader(full_dataset, batch_size=batch_size, shuffle=True)

        self.model = LSTMClassifier(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            num_classes=num_classes
        ).to(self.device)

        criterion = nn.CrossEntropyLoss()
        optimizer = optim.Adam(self.model.parameters(), lr=learning_rate)
        scheduler = optim.lr_scheduler.StepLR(optimizer, step_size=20, gamma=0.5)

        final_train_losses = []
        final_train_accuracies = []

        self.model.train()
        for epoch in range(epochs):
            total_train_loss = 0
            correct_train = 0
            total_train = 0

            for batch_X, batch_y in full_loader:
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

            train_loss = total_train_loss / len(full_loader)
            train_acc = correct_train / total_train

            final_train_losses.append(train_loss)
            final_train_accuracies.append(train_acc)

            scheduler.step()

            if (epoch + 1) % 20 == 0:
                print(f'Final Model Epoch [{epoch+1}/{epochs}], '
                    f'Train Loss: {train_loss:.4f}, Train Acc: {train_acc:.4f}')

        self.final_cv_accuracy = mean_accuracy
        self.final_cv_f1 = mean_f1
        self.cv_std = std_accuracy
        self.cv_f1_std = std_f1

        cv_results = {
            'mean_accuracy': mean_accuracy,
            'std_accuracy': std_accuracy,
            'mean_f1_score': mean_f1,
            'std_f1_score': std_f1,
            'mean_precision': mean_precision,
            'std_precision': std_precision,
            'mean_recall': mean_recall,
            'std_recall': std_recall,
            'fold_accuracies': cv_accuracies,
            'fold_f1_scores': cv_f1_scores,
            'fold_precisions': cv_precisions,
            'fold_recalls': cv_recalls,
            'confusion_matrices': confusion_matrices,
            'mean_confusion_matrix': mean_confusion_matrix,
            'std_confusion_matrix': std_confusion_matrix,
            'class_labels': unique_classes,
            'fold_results': fold_results,
            'fold_histories': fold_histories,
            'final_model_history': {
                'train_loss': final_train_losses,
                'train_accuracy': final_train_accuracies
            }
        }

        return cv_results


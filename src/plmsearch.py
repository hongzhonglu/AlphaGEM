import sys
import os
import time
import torch
import pickle
import argparse
import numpy as np
from tqdm import tqdm, trange
from logzero import logger
from plmsearchtools.plmsearch.plmsearch_util.model import plmsearch
from plmsearchtools.plmsearch.plmsearch_util.util import get_search_list, cos_similarity, euclidean_similarity, tensor_to_list


def plmsearch_search(query_embedding_dic, target_embedding_dic, device, model, search_dict):
    with torch.no_grad():
        query_proteins = list(query_embedding_dic.keys())
        query_embedding = torch.stack([query_embedding_dic[key] for key in query_proteins])
        query_embedding = query_embedding.to(device)

        target_proteins = list(target_embedding_dic.keys())
        target_embedding = torch.stack([target_embedding_dic[key] for key in target_proteins])
        target_embedding = target_embedding.to(device)

        similarity_dict = {}
        for protein in query_proteins:
            similarity_dict[protein] = {}

        cos_matrix = cos_similarity(query_embedding, target_embedding)
        cos_matrix_list = tensor_to_list(cos_matrix)

        sim_matrix = model.predict(query_embedding, target_embedding)
        sim_matrix_list = tensor_to_list(sim_matrix)

        for i, query_protein in enumerate(query_proteins):
            for j, target_protein in enumerate(target_proteins):
                similarity_dict[query_protein][target_protein] = cos_matrix_list[i][j] if (
                            cos_matrix_list[i][j] > 0.995) else cos_matrix_list[i][j] * sim_matrix_list[i][j]

        protein_pair_dict = {}
        for protein in query_proteins:
            protein_pair_dict[protein] = []

        if (search_dict == None):
            for query_protein in query_proteins:
                for target_protein in similarity_dict[query_protein]:
                    protein_pair_dict[query_protein].append(
                        (target_protein, similarity_dict[query_protein][target_protein]))
        else:
            for query_protein in query_proteins:
                for target_protein in search_dict[query_protein]:
                    protein_pair_dict[query_protein].append(
                        (target_protein, similarity_dict[query_protein][target_protein]))

            for query_protein in query_proteins:
                if (protein_pair_dict[query_protein] == []) or ((len(protein_pair_dict[query_protein]) == 1) and (
                        protein_pair_dict[query_protein][0][1] >= 0.999)):
                    protein_pair_dict[query_protein] = []
                    for target_protein in target_proteins:
                        protein_pair_dict[query_protein].append(
                            (target_protein, similarity_dict[query_protein][target_protein]))

        for query_protein in query_proteins:
            protein_pair_dict[query_protein] = sorted(protein_pair_dict[query_protein], key=lambda x: x[1],
                                                      reverse=True)

    return protein_pair_dict


def esm_similarity_search(query_embedding_dic, target_embedding_dic, device, mode='cos'):
    protein_pair_dict = {}
    for protein in query_embedding_dic:
        protein_pair_dict[protein] = []

    query_proteins = list(query_embedding_dic.keys())
    query_embedding = torch.stack([query_embedding_dic[key] for key in query_proteins])
    query_embedding = query_embedding.to(device)

    target_proteins = list(target_embedding_dic.keys())
    target_embedding = torch.stack([target_embedding_dic[key] for key in target_proteins])
    target_embedding = target_embedding.to(device)

    if mode == "cos":
        sim_matrix = cos_similarity(query_embedding, target_embedding)
    else:
        sim_matrix = euclidean_similarity(query_embedding, target_embedding)
    sim_matrix_list = tensor_to_list(sim_matrix)
    for i, query_protein in enumerate(query_proteins):
        protein_pair_dict[query_protein] = [(target_proteins[j], sim_matrix_list[i][j]) for j in
                                            range(len(sim_matrix_list[i]))]
        protein_pair_dict[query_protein] = sorted(protein_pair_dict[query_protein], key=lambda x: x[1], reverse=True)
    return protein_pair_dict

def _threshold_hits(query, target, target_names, threshold, predictor):
    """Repeat the legacy rounding and product, materializing only retained pairs."""
    cosine = np.round(cos_similarity(query, target).cpu().numpy(), 4).astype(np.float64)
    if predictor is not None:
        probability = np.round(predictor.predict(query, target).cpu().numpy(), 4)
        # The old code converted rounded values to Python floats before multiplying.
        np.multiply(cosine, probability, out=cosine, where=cosine <= 0.995)
    for scores in cosine:
        columns = np.flatnonzero(scores > threshold)
        columns = columns[np.argsort(-scores[columns], kind="stable")]
        yield [(target_names[index], float(scores[index])) for index in columns]


def _write_threshold_hits(handle, query_embeddings, target_embeddings, device, predictor, threshold):
    with torch.no_grad():
        query_names = list(query_embeddings)
        target_names = list(target_embeddings)
        target = torch.stack(list(target_embeddings.values())).to(device)
        batch_size = 50
        for i in trange(0, len(query_names), batch_size, desc="Search query proteins batch by batch"):
            names = query_names[i:i + batch_size]
            query = torch.stack([query_embeddings[name] for name in names]).to(device)
            for name, hits in zip(names, _threshold_hits(query, target, target_names, threshold, predictor)):
                handle.writelines(f"{name}\t{other}\t{score}\n" for other, score in hits)
            handle.flush()


def _read_embeddings(path):
    with open(path, "rb") as handle:
        result = pickle.load(handle)
    if not result:
        raise ValueError(f"Embedding database is empty: {path}")
    return result


def _predictor(model_path):
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    print(f"PLMSearch device: {device}", flush=True)
    if model_path is None:
        return device, None
    model = plmsearch(embed_dim=1280)
    model.load_pretrained(model_path)
    return device, model.to(device).eval()


def ss_predictor(refname, name, threshold=0.8, save_model_path="./plmsearchtools/model/plmsearch.sav"):
    query = _read_embeddings(f"./working/{name}/{name}_embedding.pkl")
    target = _read_embeddings(f"./working/{refname}_embedding.pkl")
    device, predictor = _predictor(save_model_path)
    with open(f"./working/{name}/{name}_ss_predictor_filter{threshold}", "w") as handle:
        _write_threshold_hits(handle, query, target, device, predictor, threshold)


def rhea_search(name, refname, threshold=0.8, save_model_path="./plmsearchtools/model/plmsearch.sav"):
    query = _read_embeddings(f"./working/{name}/{name}_embedding.pkl")
    device, predictor = _predictor(save_model_path)
    with open(f"./working/{name}/{name}_rhea_search_filter{threshold}", "w") as handle:
        for index in range(1, 7):
            target = _read_embeddings(f"./rhea/rhea_protembedding{index}.pkl")
            _write_threshold_hits(handle, query, target, device, predictor, threshold)
            del target


def ss_predictor_spe(refname, name, threshold=0.8, save_model_path="./plmsearchtools/model/plmsearch.sav"):
    return ss_predictor(refname, name, threshold, save_model_path)

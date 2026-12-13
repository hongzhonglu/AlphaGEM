import pandas as pd
from src.reference_mapping import map_reference_pairs


def ss_predict_choose(name, refname, threshold):
    file_path = f"./working/{name}/{name}_ss_predictor_filter{threshold}"
    pairs = []
    with open(file_path) as handle:
        for line in handle:
            query, target, score = line.rstrip().split("\t")
            if float(score) <= threshold:
                continue
            query = query.split()[0].split("|")
            target = target.split()[0].split("|")
            pairs.append((target[1] if len(target) > 1 else target[0],
                          query[1] if len(query) > 1 else query[0]))
    frame = pd.DataFrame(pairs, columns=[0, 1]).drop_duplicates()
    if refname != "pan":
        frame = map_reference_pairs(
            frame, 0, 1, refname,
            f'working/{name}/{name}_ss_homolog{threshold}_unmapped_reference.json',
        )
    frame.to_excel(f"./working/{name}/{name}_ss_homolog{threshold}.xlsx")


def ss_predict_choose_rhea(name, threshold, threshold1=0.9):
    pairs = []
    path = f"./working/{name}/{name}_rhea_search_filter{threshold1}"
    with open(path) as handle:
        for line in handle:
            query, target, score = line.strip().split("\t")[:3]
            query_id = query.split(" ")[0]
            target_id = target.split("|")[1]
            if float(score) > threshold:
                pairs.append((target_id, query_id))
    # Each former prepend inserted at index zero. Preserve that order and index on export.
    frame = pd.DataFrame(pairs[::-1], index=[0] * len(pairs))
    frame.to_excel(f"./working/{name}/{name}_rhea_homolog{threshold}.xlsx")

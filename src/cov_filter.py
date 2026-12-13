from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from threading import get_ident

import pandas as pd
from Bio import SeqIO
from tqdm import tqdm

from src.reference_mapping import map_reference_pairs


PAIR_BLAST_COLUMNS = [
    "Gene1", "Gene2", "E-value", "Score", "Identity", "Alignment Length", "COV1", "COV2",
]


def _load_pairs_fasta(path):
    return {record.id.split("|")[1] if "|" in record.id else record.id: record.seq
            for record in SeqIO.parse(path, "fasta")}


def _pair_blast(pair, scratch):
    locus, reference, target, reference_seq, target_seq = pair
    thread = get_ident()
    query_file = Path(scratch) / f"query_{thread}.fasta"
    subject_file = Path(scratch) / f"subject_{thread}.fasta"
    query_file.write_text(f">{reference}\n{reference_seq}\n", encoding="ascii")
    subject_file.write_text(f">{target}\n{target_seq}\n", encoding="ascii")
    command = ["blastp", "-query", str(query_file), "-subject", str(subject_file), "-outfmt", "6"]
    try:
        output = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"Pair BLAST failed for {reference} and {target}: {error.stderr.strip()}") from error
    min_evalue = float("inf")
    best = None
    for line in output.splitlines():
        fields = line.split("\t")
        evalue = float(fields[10])
        if evalue < min_evalue:
            min_evalue = evalue
            alignment_length = int(fields[3])
            best = (locus, target, evalue, float(fields[11]), float(fields[2]), alignment_length,
                    alignment_length / len(reference_seq), alignment_length / len(target_seq))
    return best


def result_blast(name, refname, threshold):
    """Keep BLAST statistics for each individual pair and preserve input order."""
    work = Path("working") / name
    reference_data = Path("data_available")
    reference = pd.read_excel(reference_data / f"{refname}.xlsx")
    locus_to_entry = reference.set_index("Gene Names (ordered locus)")["Entry"].to_dict()
    reference_seqs = _load_pairs_fasta(reference_data / f"{refname}.fasta")
    target_seqs = _load_pairs_fasta(work / f"{name}.fasta")
    candidate_pairs = pd.read_excel(work / f"{name}_ss_homolog{threshold}.xlsx")
    pairs = []
    for locus, target in candidate_pairs[[0, 1]].itertuples(index=False, name=None):
        entry = locus_to_entry[locus]
        if entry in reference_seqs and target in target_seqs:
            pairs.append((locus, entry, target, reference_seqs[entry], target_seqs[target]))

    rows = []
    if pairs:
        workers = int(os.environ.get("ALPHAGEM_PAIR_BLAST_THREADS", "4"))
        if workers < 1:
            raise ValueError("ALPHAGEM_PAIR_BLAST_THREADS must be a positive integer")
        with TemporaryDirectory(prefix="pair-blast-", dir=work) as scratch:
            with ThreadPoolExecutor(max_workers=min(workers, len(pairs))) as pool:
                hits = pool.map(lambda pair: _pair_blast(pair, scratch), pairs)
                rows = [hit for hit in tqdm(hits, total=len(pairs), desc="Pair BLAST") if hit is not None]
    result = pd.DataFrame(rows, columns=PAIR_BLAST_COLUMNS)
    result.to_csv(work / f"{name}_ss_{threshold}_blast_results.csv", index=False)
    return result


def get_gene_lens(query, in_folder='prots'):
    file = '%s/%s' % (in_folder, query)
    handle = open(file)
    records = SeqIO.parse(handle, "fasta")
    out = dict()

    for record in records:
        out[record.id.split('|')[1]] = len(record.seq)

    return out

def make_blast_db(id, folder='prots', db_type='prot'):

    out_file = '%s/%s.pin' % (folder, id)

    cmd_line = 'makeblastdb -in %s/%s -dbtype %s ' % (folder, id, db_type)

    print('making blast db with following command line...')
    print(cmd_line)
    subprocess.run(["makeblastdb", "-in", f"{folder}/{id}", "-dbtype", db_type], check=True)


def run_blastp(seq, db, in_folder1='prots',in_folder2=None, out="result", outfmt=6, evalue=0.001, threads=1):

    print('blasting %s vs %s' % (seq, db))
    db = '%s/%s' % (in_folder2, db)
    seq = '%s/%s' % (in_folder1, seq)
    cmd_line = 'blastp -db %s -query %s -out %s -evalue %s -outfmt %s -num_threads %i' \
               % (db, seq, out, evalue, outfmt, threads)

    print('running blastp with following command line...')
    print(cmd_line)
    subprocess.run([
        "blastp", "-db", db, "-query", seq, "-out", out,
        "-evalue", str(evalue), "-outfmt", str(outfmt), "-num_threads", str(threads),
    ], check=True)
    return out


def get_gene_lens_frame(query, in_folder='prots'):
    file = '%s/%s' % (in_folder, query)
    handle = open(file)
    records = SeqIO.parse(handle, "fasta")
    out = []

    for record in records:
        out.append({'gene': record.id.split('|')[1], 'gene_length': len(record.seq)})

    out = pd.DataFrame(out)
    return out

def get_bbh(query, subject, in_fold1,in_fold2,cov_thre):
    #     #Utilize the defined protein BLAST function
    threads = int(os.environ.get("ALPHAGEM_BBH_THREADS", "1"))
    if threads < 1:
        raise ValueError("ALPHAGEM_BBH_THREADS must be a positive integer")
    run_blastp(query, subject, in_folder1=in_fold1, in_folder2=in_fold2,
               out=f"{in_fold1}/target_bench.txt", threads=threads)
    run_blastp(subject, query, in_folder1=in_fold2, in_folder2=in_fold1,
               out=f"{in_fold1}/bench_target.txt", threads=threads)

    query_lengths = get_gene_lens_frame(query, in_fold1)
    subject_lengths = get_gene_lens_frame(subject, in_fold2)

    # Define the output file of this BLAST
    out_file = f'{in_fold1}/bbh_parsed_{str(cov_thre)}.csv'

    # Combine the results of the protein BLAST into a dataframe
    print('parsing BBHs for', query, subject)
    cols = ['gene', 'subject', 'PID', 'alnLength', 'mismatchCount', 'gapOpenCount', 'queryStart', 'queryEnd',
            'subjectStart', 'subjectEnd', 'eVal', 'bitScore']
    bbh = pd.read_csv('%s/target_bench.txt' % (in_fold1), sep='\t', names=cols)
    bbh['gene']=bbh['gene'].apply(lambda x: x.split('|')[1])
    bbh['subject'] = bbh['subject'].apply(lambda x: x.split('|')[1])
    bbh = pd.merge(bbh, query_lengths)
    bbh['COV'] = bbh['alnLength'] / bbh['gene_length']

    bbh2 = pd.read_csv('%s/bench_target.txt' % (in_fold1), sep='\t', names=cols)
    bbh2['gene']=bbh2['gene'].apply(lambda x: x.split('|')[1])
    bbh2['subject']=bbh2['subject'].apply(lambda x: x.split('|')[1])
    bbh2 = pd.merge(bbh2, subject_lengths)
    bbh2['COV'] = bbh2['alnLength'] / bbh2['gene_length']

    bbh.to_csv(f"{in_fold1}/bbh_cov.csv")
    bbh2.to_csv(f"{in_fold1}/bbh2_cov.csv")
# define a function to get Bi-Directional BLASTp Best Hits

def bbh_analysis(query, subject, in_fold1,in_fold2,cov_thre):
    # #     #Utilize the defined protein BLAST function
    # run_blastp(query, subject,in_folder1=in_fold1,in_folder2=in_fold2,out="%s/target_bench.txt"%in_fold1)
    # run_blastp(subject, query,in_folder1=in_fold2,in_folder2=in_fold1,out="%s/bench_target.txt"%in_fold1)
    #
    # query_lengths = get_gene_lens_frame(query, in_fold1)
    # subject_lengths = get_gene_lens_frame(subject, in_fold2)
    #
    # # Define the output file of this BLAST
    out_file = f'{in_fold1}/bbh_parsed_{str(cov_thre)}.csv'
    #
    # # Combine the results of the protein BLAST into a dataframe
    # print('parsing BBHs for', query, subject)
    # cols = ['gene', 'subject', 'PID', 'alnLength', 'mismatchCount', 'gapOpenCount', 'queryStart', 'queryEnd',
    #         'subjectStart', 'subjectEnd', 'eVal', 'bitScore']
    # bbh = pd.read_csv('%s/target_bench.txt' % (in_fold1), sep='\t', names=cols)
    # bbh = pd.merge(bbh, query_lengths)
    # bbh['COV'] = bbh['alnLength'] / bbh['gene_length']
    #
    # bbh2 = pd.read_csv('%s/bench_target.txt' % (in_fold1), sep='\t', names=cols)
    # bbh2 = pd.merge(bbh2, subject_lengths)
    # bbh2['COV'] = bbh2['alnLength'] / bbh2['gene_length']
    bbh=pd.read_csv(f"{in_fold1}/bbh_cov.csv")
    bbh2=pd.read_csv(f"{in_fold1}/bbh2_cov.csv")
    out = pd.DataFrame(columns=list(bbh.columns) + ["BBH"])
    # Filter the genes based on coverage
    bbh = bbh[bbh.COV >= cov_thre]
    bbh2 = bbh2[bbh2.COV >= cov_thre]
    # bbh.to_csv(f"{in_fold1}/bbh_cov.csv")
    # bbh2.to_csv(f"{in_fold1}/bbh2_cov.csv")
    # Delineate the best hits from the BLAST
    for g in bbh.gene.unique():
        res = bbh[bbh.gene == g]
        if len(res) == 0:
            continue
        best_hit = res.loc[res.PID.idxmax()].copy()
        best_gene = best_hit.subject
        res2 = bbh2[bbh2.gene == best_gene]
        if len(res2) == 0:
            continue
        best_hit2 = res2.loc[res2.PID.idxmax()]
        best_gene2 = best_hit2.subject
        if g == best_gene2:
            best_hit['BBH'] = '<=>'
        else:
            best_hit['BBH'] = '->'
        out = pd.concat([out, pd.DataFrame(best_hit).transpose()])

    # Save the final file to a designated CSV file
    out.to_csv(out_file)
    return out



def bbh(name,refname,threshold,cov_thre=0.25,pid_thre=60.0,direction="direct"):
    make_blast_db(f"{name}.fasta", f"./working/{name}")
    #make_blast_db(f"{refname}.fasta", "./working")
    query=f"{name}.fasta"
    subject=f"{refname}.fasta"
    infold1=f"./working/{name}/"
    infold2="./data_available/"
    # Recompute against the current FASTAs: a coverage-only cache key does not
    # identify the input proteomes or reference species.
    get_bbh(query, subject, infold1, infold2, cov_thre)
    bbh_df = bbh_analysis(query, subject, infold1, infold2, cov_thre)
    if direction=="bidirect":
        bbh_df = bbh_df[bbh_df["BBH"] == '<=>']
    else:
        pass
    bbh_df = bbh_df[bbh_df["PID"] > pid_thre].copy()
    bbh_df = map_reference_pairs(
        bbh_df, 'subject', 'gene', refname,
        f'working/{name}/{name}_bbh_unmapped_reference.json',
    )
    bbh_df.rename(columns={"subject": "Gene1", "gene": "Gene2"}, inplace=True)
    bbh_df.to_excel(
            f"./working/{name}/{name}_ss{threshold}_bbh_pid{str(pid_thre)}_cov{str(cov_thre)}_{direction}.xlsx")


def cov_filter(name,refname,threshold,cov_threshold,id_threshold):
    df=pd.read_csv(f"./working/{name}/{name}_ss_{str(threshold)}_blast_results.csv")
    df = df[df["COV1"] > cov_threshold]
    df = df[df["COV2"] > cov_threshold]
    df = df[df["Identity"] > id_threshold]
    df.to_csv(f"./working/{name}/{name}_ss_{str(threshold)}_blast_cov{str(cov_threshold)}_id{str(id_threshold)}.csv")

    return df

def merge(name,refname,threshold,cov_threshold,id_threshold,cov_thre,pid_thre,direction):
    bbh_df=pd.read_excel(f"./working/{name}/{name}_ss{threshold}_bbh_pid{str(pid_thre)}_cov{str(cov_thre)}_{direction}.xlsx")
    df=pd.read_csv(f"./working/{name}/{name}_ss_{str(threshold)}_blast_cov{str(cov_threshold)}_id{str(id_threshold)}.csv")
    if len(bbh_df) != 0:
        merged_df = pd.merge(bbh_df, df, on=['Gene1', 'Gene2'], how="outer")
    else:
        merged_df = df
    merged_df.to_excel(f"./working/{name}/{name}_ss{threshold}_cov{str(cov_threshold)}_id{str(id_threshold)}_bbh_pid{str(pid_thre)}_cov{str(cov_thre)}_{direction}.xlsx", header=True)

# def evaluate(name,refname,threshold,cov_threshold,cov_thre,pid_thre,direction):
#     gxss = pd.read_excel(f"./working/{name}/{name}_ss{threshold}_cov{str(cov_threshold)}_bbh_pid{str(pid_thre)}_cov{str(cov_thre)}_{direction}.xlsx")
#     gs = pd.read_excel(f"./ju/juzhen/juzhen_homolog_{name}.xlsx")
#     ssc = set(gxss["Gene1"])
#     benc = set(gs[0])
#     # 定义两个集合
#     set1 = ssc
#     set2 = benc
#
#     # 计算独立部分和交集的数量
#     only_set1 = len(set1 - set2)
#     only_set2 = len(set2 - set1)
#     intersection = len(set1 & set2)
#
#     # 创建Venn图
#     venn = venn2(subsets=(only_set1, only_set2, intersection), set_labels=('ss_predictor', 'benchmark'))
#     plt.title(f"bbh_pid04_cov025({name})")
#     output_path = f'./working/{name}/{name}_ss{threshold}_cov{str(cov_threshold)}_bbh_pid{str(pid_thre)}_cov{str(cov_thre)}_{direction}.png'
#     plt.savefig(output_path, format='png', dpi=300)
#     # 显示图形
#     plt.show()

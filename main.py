"""
BIOINF 575 - Project 2: KEGG Crosstalk Analysis

Team 1:
    Ian McCue
    Judy Wang
    Hani Park

Description:
    Analyze gene overlap among human KEGG pathways,
    identify highly connected genes, and investigate
    pathway relationships through individual features.

Required packages:
    pandas, numpy, matplotlib, matplotlib-venn, networkx

Additional package installation:
    conda install -c conda-forge matplotlib-venn networkx

Usage:
    python3 Team1_Project2.py DATA_DIR OUT_DIR

Testing:
    python3 -m pytest -q Team1_Project2.py
"""
##############################################################################################
# Necessary imports (bioinf575 kernel compatabile)
import urllib.request
import sys
from pathlib import Path
from itertools import combinations
from collections import deque
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
###############################################################################################
# Additional dependency (not included in bioinf575 environment)
# conda install -c conda-forge matplotlib-venn networkx
from matplotlib_venn import venn3
import networkx as nx
###############################################################################################
# Configuration Variables - Task A 
# Ian McCue
# Task 1 - Data Import 

DEFAULT_DATA_DIR = Path("data")
DEFAULT_OUT_DIR  = Path("output")

PATHWAYS_FILENAME = "pathways.tsv"
LINKS_FILENAME    = "links.tsv"
GENES_FILENAME    = "genes.tsv"

# KEGG REST endpoints (project instructions) and the file each one is saved to
KEGG_FILES = [
    (PATHWAYS_FILENAME, "https://rest.kegg.jp/list/pathway/hsa"),
    (LINKS_FILENAME,    "https://rest.kegg.jp/link/pathway/hsa"),
    (GENES_FILENAME,    "https://rest.kegg.jp/list/hsa"),
]

# Merged table (Task 1): output file and the column names required by the project
MERGED_FILENAME = "KEGG_merged.csv"
MERGED_COLUMNS = {
    "gene_id": "GENE_ID",
    "gene_name": "GENE_SYMBOL",
    "pathway_id": "PATHWAY_ID",
    "pathway_name": "PATHWAY_NAME",
}

# Individual Feature (Ian McCue) - output file
GENE_LINK_RANK_FILENAME = "ranked_KEGG_genes_links_to_metabolism.csv"

###############################################################################################
# Configuration variables - Task C and Individual Feature (instead of hard-coding)
# Hani Park
# Task 4 - Gene ranking
GENE_ID_COL = "gene_id"
GENE_NAME_COL = "gene_name"
PATHWAY_ID_COL = "pathway_id"

GENE_RANK_COLUMNS = (
    "GENE_ID",
    "GENE_SYMBOL",
    "NUMBER_OF_PATHWAYS",
    "RANK"
)

GENE_RANK_FILENAME = "KEGG_gene_rank.csv"

# Task 4 - Common pathways
N_TOP_GENES = 4
MIN_TOP_GENES = 2
COMMON_PATHWAYS_FILENAME = "KEGG_top_genes_common_pathways.txt"

# Task 5 - Venn diagram
N_VENN_GENES = 3
VENN_FILENAME = "KEGG_top3_genes_venn.png"

# Individual Feature - Jaccard ranking
JACCARD_RANK_FILENAME = "KEGG_jaccard_rank.csv"

# Individual Feature - Overlap comparison and classification
OVERLAP_QUANTILE = 0.75
OVERLAP_COMPARISON_FILENAME = "KEGG_overlap_comparison.csv"

# Individual Feature - Visualization
RANK_COMPARISON_FILENAME = "KEGG_rank_comparison.png"
OVERLAP_CATEGORIES_FILENAME = "KEGG_overlap_categories.png"
###############################################################################################
# Configuration variables - Task B and feature (instead of hard-coding)
# Judy Wang
CROSSTALK_FILENAME = "KEGG_crosstalk.csv"
CROSSTALK_NO_OVERVIEW_FILENAME = "KEGG_crosstalk_no_overview.csv"
PATHWAY_GROUPS_FILENAME = "KEGG_pathway_groups.csv"

# Column names of the crosstalk table, in output order
CROSSTALK_COLUMNS = (
    "PATHWAY_ID1",
    "PATHWAY_NAME1",
    "PATHWAY_ID2",
    "PATHWAY_NAME2",
    "NUMBER_OF_OVERLAPPING_GENES",
    "LIST_OF_OVERLAPPING_GENES",
)

# KEGG overview pathways are numbered hsa01100 - hsa01399 (project instructions)
OVERVIEW_MIN = 1100
OVERVIEW_MAX = 1399

# Minimum number of shared genes for two pathways to be connected in the network (feature)
MIN_SHARED_GENES = 5
###############################################################################################
# 1. Load
# Ian McCue Contributions (Task A)

def download_kegg(data_dir):
    """
    Download KEGG data files 

    Parameters:
    data_dir (str or Path): The directory where KEGG data files will be downloaded.

    Returns:
    dict: Maps "pathways", "links" and "genes" to the Path of each downloaded file.

    Author: Ian McCue
    """
    if data_dir is None:
        raise ValueError("data_dir cannot be empty. Please provide a valid directory path.") #Provides clear guidance on a common error of forgotten input. 

    data_dir = Path(data_dir) #Creating data_dir as a Path object avoids extra code and easier manipulation of downloaded files
    data_dir.mkdir(parents=True, exist_ok=True) #Prevents direcotry over writing and saves user need to create the directory manually.
    
    for file_name, url in KEGG_FILES:
        file_path = data_dir / file_name
        if file_path.exists():
            print(f"{file_name} already exists. Skipping download.")
        else:
            urllib.request.urlretrieve(url, file_path)  # Standard library handles Path objects natively
            print(f"Successfully downloaded {file_name} to {file_path}.")

    return {"pathways": data_dir / PATHWAYS_FILENAME, "links": data_dir / LINKS_FILENAME, "genes": data_dir / GENES_FILENAME} #Nested the directory inside a dictionary for easier calling in functoins and main 

def parse_gene_symbols(gene_name):
    """
    Parse gene symbols from the KEGG genes.tsv file.

    Parameters:
    gene_name (str): The name of the gene to parse.

    Returns:
    primary_gene_name: A string of the primary (first) gene name in gene.tsv

    Author: Ian McCue
    """
    if not isinstance(gene_name, str):
        raise ValueError("gene_name is empty, check gene.tsv file") #draws users attention to issues with gene.tsv name column if empty 

    isolated_gene_names  = gene_name.split(";")[0] #Creating this variable to make splitting of first gene name easier
    primary_gene_name  = isolated_gene_names.split(",")[0]

    return primary_gene_name

def read_genes(genes):
    """
    Read the KEGG genes.tsv file into a pandas DataFrame.

    Parameters:
    genes (str or Path): Path to genes.tsv.


    Returns:
    dict: Maps gene IDs (e.g. "hsa:3073") to gene symbols (e.g. "HEXA").

    Author: Ian McCue
    """
    genes = Path(genes)
    if not genes.exists():
        raise ValueError(f"{genes} does not exist. Check download_kegg function to ensure genes.tsv is downloaded correctly.") 
    
    df_genes = pd.read_csv(
        genes,
        sep="\t",
        usecols=[0,3],
        header=None,
        names=["gene_id", "gene_name"],
        dtype=str,
    )

    df_genes["gene_id"] = df_genes["gene_id"].str.strip()
    df_genes["gene_name"] = df_genes["gene_name"].fillna("").str.strip() #These two lines were added to each read fxn after an initial test returned NaNs in df_main
    df_genes["gene_name"] = df_genes["gene_name"].apply(parse_gene_symbols)

    return dict(zip(df_genes["gene_id"], df_genes["gene_name"]))  #opted for dictoinaries instead of DataFrames for these fxns for easier code in main 

def read_pathways(pathways):
    """
    Read the KEGG pathways.tsv file into a pandas DataFrame.

    Parameters:
    pathways (str or Path): Path to pathways.tsv.

    Returns:
    dict: Maps pathway IDs (e.g. "hsa00511") to pathway names. 

    Author: Ian McCue
    """
    pathways = Path(pathways)
    if not pathways.exists():
            raise ValueError(f"{pathways} does not exist. Check download_kegg function to ensure pathways.tsv is downloaded correctly.") 
    
    df_pathways = pd.read_csv(
        pathways,
        sep="\t",
        header=None,
        names=["pathway_id", "pathway_name"],
        usecols=[0, 1],
        dtype=str,
    )

    df_pathways["pathway_id"] = df_pathways["pathway_id"].str.strip()
    df_pathways["pathway_name"] = df_pathways["pathway_name"].fillna("").str.strip()

    return dict(zip(df_pathways["pathway_id"], df_pathways["pathway_name"]))  

def read_links(links):
    """
    Read the KEGG links.tsv file into a pandas DataFrame.

    Parameters:
    links (str or Path): Path to links.tsv.

    Returns:
    pd.DataFrame: Columns gene_id and pathway_id ("path:" removed), one row per gene and pathway.
   
    Author: Ian McCue
    """
    links = Path(links)

    if not links.exists():
        raise ValueError(f"{links} does not exist. Check download_kegg function to ensure links.tsv is downloaded correctly.") 
    
    df_links = pd.read_csv(
        links,
        sep="\t",
        header=None,
        names=["gene_id", "pathway_id"],
        usecols=[0, 1],
        dtype=str,
    )

    df_links["gene_id"] = df_links["gene_id"].str.strip()
    df_links["pathway_id"] = df_links["pathway_id"].str.strip()
    df_links["pathway_id"] = df_links["pathway_id"].str.split(":").str[-1]
    return df_links

###############################################################################################
###############################################################################################
# 2. Analysis
# Judy Wang Contributions (Task B)


def sets_by(merged, key, values):
    """
    Group a DataFrame by key and return a dictionary of sets.

    Input:
    merged (pd.DataFrame): DataFrame containing KEGG data.
    key (str): Column to group by.
    values (str): Column containing values to collect.

    Output:
    dict: Dictionary mapping each key (pathway) to a set of values (genes).

    Example:
    rows (P1, A), (P1, B), (P1, A), (P2, B) -> {"P1": {"A", "B"}, "P2": {"B"}}

    Author: Judy Wang
    """

    # removing rows with missing values
    merged = merged.dropna(subset=[key, values])

    # grouping by key and collecting values into sets
    grouped = merged.groupby(key)[values].apply(set)

    return grouped.to_dict()


def shared_genes(genes_of):
    """
    Find pairs of pathways that share at least one gene.

    Input:
    genes_of (dict): Dictionary mapping pathway IDs to gene sets.

    Output:
    dict: Dictionary mapping pathway pairs to shared gene sets.

    Example:
    {"P1": {A, B, C}, "P2": {B, C, D}, "P3": {E}} -> {("P1", "P2"): {B, C}}

    Author: Judy Wang
    """
    # finding shared genes for every unique pair of pathways (sorted so each pair only appears once)
    # and keeping pairs with at least one shared gene
    return {
        (pathway1, pathway2): overlap
        for pathway1, pathway2 in combinations(sorted(genes_of), 2)
        if (overlap := genes_of[pathway1] & genes_of[pathway2])
    }


def crosstalk_table(pairs, names, columns=CROSSTALK_COLUMNS, gene_sep=";"):
    """
    Create a DataFrame summarizing overlapping genes between pathways.

    Input:
    pairs (dict): Dictionary mapping pathway pairs to shared genes.
    names (dict): Dictionary mapping pathway IDs to pathway names.
    columns (sequence of 6 str): Output column names, in this order: pathway ID 1, pathway name 1, 
        pathway ID 2, pathway name 2, number of overlapping genes, list of overlapping genes.
        Default: CROSSTALK_COLUMNS (the names required by the project).
    gene_sep (str): Separator used to join the overlapping genes into one string. Default ";".

    Output:
    pd.DataFrame: Crosstalk table sorted by number of overlapping genes.

    Example:
    pairs {("P1", "P3"): {A}, ("P1", "P2"): {C, A, B}} ->
        P1, P2, 3, "A;B;C"   (first: more overlapping genes)
        P1, P3, 1, "A"

    Author: Judy Wang
    """

    columns = list(columns)
    id1_col, id2_col, count_col = columns[0], columns[2], columns[4]

    # building one row per pathway pair with a list comprehension
    rows = [
        (pathway1, names.get(pathway1, ""),
         pathway2, names.get(pathway2, ""),
         len(genes), gene_sep.join(sorted(genes)))
        for (pathway1, pathway2), genes in pairs.items()
    ]

    # converting rows into a DataFrame and sorting by decreasing number of overlapping genes
    df = pd.DataFrame(rows, columns=columns)
    df = df.sort_values(
        by=[count_col, id1_col, id2_col],
        ascending=[False, True, True]
    )

    return df.reset_index(drop=True)


def is_overview(pathway_id, low=OVERVIEW_MIN, high=OVERVIEW_MAX, prefix="hsa"):
    """
    Check whether a pathway is an overview pathway.

    Input:
    pathway_id (str): KEGG pathway ID.
    low (int): Smallest overview pathway number. Default 1100.
    high (int): Largest overview pathway number. Default 1399.
        The range hsa01100 - hsa01399 is the KEGG "Global and overview maps" range given in the project instructions.
    prefix (str): Organism prefix of the pathway IDs. Default "hsa" (human).

    Output:
    bool: True if overview pathway, False otherwise.

    Example:
    "hsa01100" -> True, "hsa01399" -> True, "hsa01400" -> False, "hsa00010" -> False

    Author: Judy Wang
    """

    # checking the organism prefix
    if not pathway_id.startswith(prefix):
        return False

    # removing the prefix to keep only the pathway number
    number = pathway_id[len(prefix):]

    if not number.isdigit():
        return False

    # checking whether the number is in the overview range
    return low <= int(number) <= high


###############################################################################################
###############################################################################################
# Task C - Gene ranking and common pathways
# Hani Park Contributions 

# Task 4 - Top genes 
def count_gene_pathways(
    merged,
    gene_id_col=GENE_ID_COL,
    gene_name_col=GENE_NAME_COL,
    pathway_id_col=PATHWAY_ID_COL,
    columns=GENE_RANK_COLUMNS
):
    """
    Count the number of unique pathways associated with each gene.

    Input:
        merged (pd.DataFrame): Merged KEGG data.
        gene_id_col (str): Gene ID column.
        gene_name_col (str): Gene symbol column.
        pathway_id_col (str): Pathway ID column.
        columns (tuple): Output column names.

    Output:
        pd.DataFrame: Gene IDs, gene symbols, and unique
        pathway counts.

    Author: Hani Park
    """
    id_col, symbol_col, count_col, _ = columns

    gene_counts = (
        merged.groupby([gene_id_col, gene_name_col])[pathway_id_col]
        .nunique()
        .reset_index(name=count_col)
    )

    gene_counts = gene_counts.rename(columns={
        gene_id_col: id_col,
        gene_name_col: symbol_col
    })

    return gene_counts


def rank_genes(
    merged,
    output_path,
    columns=GENE_RANK_COLUMNS
):
    """
    Rank genes by their number of unique pathways.

    Genes with equal pathway counts share the same rank
    (1, 2, 2, 4). Ties are ordered alphabetically by gene symbol.

    Input:
        merged (pd.DataFrame): Merged KEGG data.
        output_path (str or Path): Path to save the CSV file.
        columns (tuple): Output column names.

    Output:
        pd.DataFrame: Ranked genes and pathway counts.
        Saves the ranking table as a CSV file.

    Author: Hani Park
    """
    id_col, symbol_col, count_col, rank_col = columns

    gene_counts = count_gene_pathways(
        merged, columns=columns
    )

    gene_counts = gene_counts.sort_values(
        by=[count_col, symbol_col],
        ascending=[False, True]
    ).reset_index(drop=True)

    gene_counts[rank_col] = (
        gene_counts[count_col]
        .rank(ascending=False, method="min")
        .astype(int)
    )

    gene_counts = gene_counts[list(columns)]

    gene_counts.to_csv(output_path, index=False)

    print(f"\nSuccessfully saved '{output_path}'.")

    return gene_counts

def find_common_pathways(
    pathways_of,
    ranked_genes,
    n_top=N_TOP_GENES,
    min_top=MIN_TOP_GENES,
    gene_id_col=GENE_RANK_COLUMNS[0]
):
    """
    Find pathways shared by the highest-ranked genes.

    Input:
        pathways_of (dict): Maps gene IDs to pathway sets.
        ranked_genes (pd.DataFrame): Ranked gene table.
        n_top (int): Initial number of genes. Default is 4,
            as specified in the project instructions.
        min_top (int): Minimum number of genes. Default is 2
            because overlap requires at least two genes.
        gene_id_col (str): Gene ID column in the ranking table.

    Output:
        top_genes (list): Selected gene IDs.
        common (list): Sorted common pathway IDs.

    Author: Hani Park
    """
    if min_top < 2 or n_top < min_top:
        raise ValueError("Invalid number of top genes.")

    top_genes = []
    common = set()

    n_top = min(n_top, len(ranked_genes))

    for n in range(n_top, min_top - 1, -1):

        top_genes = ranked_genes.head(n)[gene_id_col].tolist()

        gene_sets = [
            pathways_of[gene] for gene in top_genes
        ]

        common = set.intersection(*gene_sets)

        if common:
            break

    return top_genes, sorted(common)


def save_common_pathways(
    top_genes,
    common,
    ranked_genes,
    output_path,
    gene_id_col=GENE_RANK_COLUMNS[0],
    gene_symbol_col=GENE_RANK_COLUMNS[1]
):
    """
    Save selected genes and their common pathways.

    Input:
        top_genes (list): Selected gene IDs.
        common (list): Common pathway IDs.
        ranked_genes (pd.DataFrame): Ranked gene table.
        output_path (str or Path): Path to save the TXT file.
        gene_id_col (str): Gene ID column.
        gene_symbol_col (str): Gene symbol column.

    Output:
        None: Saves selected genes and common pathways
        to a text file.

    Author: Hani Park
    """
    gene_symbols = ranked_genes.set_index(
        gene_id_col
    )[gene_symbol_col].to_dict()

    with open(output_path, "w") as f:

        f.write(f"Top {len(top_genes)} Genes:\n")

        for gene in top_genes:
            f.write(f"{gene} ({gene_symbols[gene]})\n")

        f.write("\nCommon Pathways:\n")

        if common:
            f.write("\n".join(common) + "\n")
        else:
            f.write("No common pathways found.\n")

    print(f"\nSuccessfully saved '{output_path}'.")


def common_pathways(
    pathways_of,
    ranked_genes,
    output_path,
    n_top=N_TOP_GENES
):
    """
    Identify and save pathways shared by the top-ranked genes.

    Input:
        pathways_of (dict): Maps gene IDs to pathway sets.
        ranked_genes (pd.DataFrame): Ranked gene table.
        output_path (str or Path): Path to save the TXT file.
        n_top (int): Initial number of top genes.

    Output:
        top_genes (list): Selected gene IDs.
        common (list): Sorted common pathway IDs.

    Author: Hani Park
    """
    top_genes, common = find_common_pathways(
        pathways_of,
        ranked_genes,
        n_top=n_top
    )

    save_common_pathways(
        top_genes,
        common,
        ranked_genes,
        output_path
    )

    return top_genes, common

# 3. Plots
# Task 5 - Plot
def plot_venn3(contents, output_path):
    """
    Generate a Venn diagram showing pathway overlap
    among the top three genes.

    Input:
        contents (dict): Maps three gene symbols to
            sets of pathway IDs.
        output_path (str or Path): Path to save the figure.

    Output:
        None: Saves the Venn diagram as a PNG file.

    Author: Hani Park
    """
    plt.figure(figsize = (7,7))

    # Create a Venn diagram
    venn3(subsets = list(contents.values()),
          set_labels = list(contents.keys()),
          set_colors = ("#FFED29", "#FFB7D5", "#4292C6"),
          alpha = 0.8
    )

    # Figure
    plt.suptitle(
        "KEGG Pathways Overlap Among the Top 3 Genes",
        fontsize = 13,
        fontweight = "bold"
    )

    plt.savefig(output_path, dpi = 500, bbox_inches = "tight")
    plt.close()

    print(f"\nSuccessfully saved '{output_path}'.")


###############################################################################################
###############################################################################################
# Individual Features
# 4. Feature - Ian McCue

"""
Research Question: What metabolic genes across all disease categories act as signalling hubs?

Background: Certain genes play larger roles than others in a multitude of diseases. Understanding which candidates play a larger role across disease types
is vital knowledge for pan-therapeutic strategies in the clinic. A signalling hub in the KEGG dataset is defined as the combination of links per metabolic pathway and disease pathway,
mathematically defined as the multiplicative sum of the number of pathways in both sets. Computing and ranking the number of genes by total links produces an indexable list of all major genes.

Motivation: Understanding genes that have high links between metabolism and disease pathways will uncover broad spectrum targets for therapuetics across diseases, leading to 
"pan" effective medications that target central metabolic disruptions across disease types.

AI Disclaimer: Google Gemini was employed in consultation of this idea's relvance and adherence to project insturctions, in addition to coding support for syntax and debugging. Outputs were checked by prompts
requesting explanation of strategy choice and alternatives. 
"""


def gene_link_rank(df_filtered):
    """
    Score and rank genes linking disease (hsa05*) and metabolic (hsa00*/hsa01*) pathways.
    Link strength is the multiplicative product of unique metabolic and disease pathways per gene.
    Return a csv of genes with the most links between both pathways that lists disease pathways with most links in descending order. 
    """
    metab_pathways = {}
    disease_pathways = {}
    pathway_labels = {}

    has_pathway_names = "pathway_name" in df_filtered.columns
    pathway_names_col = (
        df_filtered["pathway_name"]
        if has_pathway_names
        else [None] * len(df_filtered)
    )

    for gene_symbol, pathway_id, pathway_name in zip(
        df_filtered["gene_name"],
        df_filtered["pathway_id"],
        pathway_names_col,
    ):
        if pd.isna(gene_symbol) or pd.isna(pathway_id):
            continue
        if not gene_symbol or is_overview(pathway_id):
            continue

        if pathway_id not in pathway_labels:
            if has_pathway_names and pd.notna(pathway_name):
                clean_name = str(pathway_name).replace(" - Homo sapiens (human)", "")
                pathway_labels[pathway_id] = f"{pathway_id} ({clean_name})"
            else:
                pathway_labels[pathway_id] = pathway_id

        if pathway_id.startswith(("hsa00", "hsa01")):
            metab_pathways.setdefault(gene_symbol, set()).add(pathway_id)
        elif pathway_id.startswith("hsa05"):
            disease_pathways.setdefault(gene_symbol, set()).add(pathway_id)

    shared_genes = metab_pathways.keys() & disease_pathways.keys()

    disease_hub_counts = {}
    for gene_symbol in shared_genes:
        for pid in disease_pathways[gene_symbol]:
            disease_hub_counts[pid] = disease_hub_counts.get(pid, 0) + 1

    linked_gene_list = {
        "gene_symbol": [],
        "metab_pathway_link": [],
        "disease_pathway_link": [],
        "link_strength": [],
        "disease_pathways": [],
    }

    for gene_symbol in shared_genes:
        metab_link_count = len(metab_pathways[gene_symbol])
        disease_link_count = len(disease_pathways[gene_symbol])

        sorted_disease_pids = sorted(
            disease_pathways[gene_symbol],
            key=lambda pid: (-disease_hub_counts[pid], pid),
        )
        disease_list_str = "; ".join(
            pathway_labels[pid] for pid in sorted_disease_pids
        )

        linked_gene_list["gene_symbol"].append(gene_symbol)
        linked_gene_list["metab_pathway_link"].append(metab_link_count)
        linked_gene_list["disease_pathway_link"].append(disease_link_count)
        linked_gene_list["link_strength"].append(metab_link_count * disease_link_count)
        linked_gene_list["disease_pathways"].append(disease_list_str)

    gene_link_df = pd.DataFrame(linked_gene_list)
    gene_link_df = gene_link_df.sort_values(
        by=["link_strength", "gene_symbol"],
        ascending=[False, True],
    ).reset_index(drop=True)

    return gene_link_df


# 4. Feature - Judy Wang

"""
Research Question:
Which KEGG pathways are part of the same groups based on their shared genes and which groups contain the largest number of pathways?

Background:
KEGG pathways often share genes, meaning that different biological processes are interconnected. The crosstalk table (Task B) finds
pairs of pathways that share genes, but it does not show how many pathways are connected together, directly or through other pathways.
In this feature, KEGG pathways are represented as a network: each pathway is a node, and an edge connects two pathways if they share
at least MIN_SHARED_GENES (5) genes. Overview pathways (hsa01100 - hsa01399) are excluded because they combine many other pathways
and would connect almost everything. Breadth-first search (BFS) is used to find connected groups (groups of pathways that are linked
directly or indirectly) and the result is validated against NetworkX.

Motivation:
- Biological: a group of pathways that share many genes points to a larger functional module, where a change in one shared gene
  can affect several biological processes at once. The largest groups show which processes are the most interconnected in human cells. 
  This is also very relevant to disease: KEGG includes disease pathways (eg. cancer and neurodegenerative diseases) and if a disease 
  pathway falls in the same group as signaling or metabolic pathways, a drug acting on their shared genes could affect all of them.
  This can help explain why one disease affects several processes at once and why a drug aimed at one pathway may cause side effects 
  in others.
- Technical: the crosstalk table only lists pairs. Finding groups requires following chains of pairs (A-B, B-C, C-D), which is a
  graph traversal problem. BFS solves it in time proportional to the number of pathways plus edges.

Follow-up use of the answer:
- In pathway enrichment analysis, overlapping pathways often come out significant together because they contain the same genes.
  Researchers can use the groups to recognize these redundant results and report one representative pathway per group.
- The genes shared within a large group are candidates for follow-up experiments or drug targets that affect several processes.
"""

def build_pathway_network(pairs, min_shared=MIN_SHARED_GENES, pathways=None):
    """
    Build a network of KEGG pathways based on shared genes.

    Input:
        pairs (dict): Maps pathway pairs to sets of shared genes (output of shared_genes()).
        min_shared (int): Minimum number of shared genes required for an edge. Default MIN_SHARED_GENES (5).
            A single shared gene is a weak link, since many signaling genes (e.g. MAPK and PI3K family genes)
            appear in dozens of pathways. 5 follows the threshold suggested in the project.
        pathways (iterable): All pathway IDs to include as nodes, including isolated pathways. Default None.

    Output:
        network (dict): Maps each pathway ID to the set of pathway IDs it is connected to.

    Pseudocode:
        network = empty dictionary
        for each pathway in pathways (if given): if not overview -> add it as a node with no neighbors
        for each (pathway1, pathway2) pair and its shared genes:
            skip the pair if either pathway is an overview pathway
            add both pathways as nodes if they are not there yet
            if number of shared genes >= min_shared: connect pathway1 and pathway2 (in both directions)
        return network

    Example (min_shared = 5):
        pairs {(A, B): 5 genes, (B, C): 6 genes, (C, D): 2 genes, (D, E): 5 genes}, pathways {A, B, C, D, E, F}
        -> {A: {B}, B: {A, C}, C: {B}, D: {E}, E: {D}, F: {}}   (C-D has only 2 shared genes, so no edge)

    Author: Judy Wang
    """
    network = {}

    # adding all non-overview pathways as nodes
    if pathways is not None:
        for pathway in pathways:
            if not is_overview(pathway):
                network[pathway] = set()

    # looping through each pair of pathways
    for (pathway1, pathway2), genes in pairs.items():

        # excluding overview pathways
        if is_overview(pathway1) or is_overview(pathway2):
            continue

        # adding pathways to the network
        network.setdefault(pathway1, set())
        network.setdefault(pathway2, set())

        # connecting pathways that share at least min_shared genes
        if len(genes) >= min_shared:
            network[pathway1].add(pathway2)
            network[pathway2].add(pathway1)

    return network


def find_connected_groups(network):
    """
    Identify connected groups of pathways using breadth-first search (BFS).

    Input:
        network (dict): Maps each pathway to its connected pathways (output of build_pathway_network()).

    Output:
        groups (list): List of sets of pathway IDs, sorted by group size (largest first).

    Pseudocode:
        visited = empty set, groups = empty list
        for each pathway in the network:
            if pathway is already visited: skip it
            start a new group and a queue containing this pathway; mark it visited
            while the queue is not empty:
                take the first pathway out of the queue and add it to the group
                for each neighbor of that pathway: if not visited, mark it visited and add it to the queue
            add the group to groups
        sort groups from largest to smallest and return them

    Example:
        {A: {B}, B: {A, C}, C: {B}, D: {E}, E: {D}, F: {}}
        -> [{A, B, C}, {D, E}, {F}]

    Author: Judy Wang
    """
    visited = set()
    groups = []

    # looping through all pathways in the network
    for pathway in network:

        # skipping pathways that have already been visited
        if pathway in visited:
            continue

        group = set()
        queue = deque([pathway])
        visited.add(pathway)

        # performing breadth-first search
        while queue:

            current = queue.popleft()
            group.add(current)

            # visiting all neighboring pathways
            for neighbor in network[current]:

                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)

        # saving the connected group
        groups.append(group)

    # sorting groups from largest to smallest
    groups.sort(key=len, reverse=True)

    return groups


def matches_networkx(network, groups):
    """
    Check that the BFS groups are the same as the connected components found by NetworkX.

    Input:
        network (dict): Maps each pathway to its connected pathways.
        groups (list): List of sets of pathway IDs (output of find_connected_groups()).

    Output:
        bool: True if both methods find the same groups (in any order), False otherwise.

    Example:
        network {A: {B}, B: {A}, C: {}} and groups [{A, B}, {C}] -> True

    Author: Judy Wang
    """
    graph = nx.Graph(network)
    nx_groups = nx.connected_components(graph)

    # comparing as sets of frozensets so the order of groups and pathways does not matter
    return {frozenset(group) for group in groups} == {frozenset(group) for group in nx_groups}


def groups_table(groups, names):
    """
    Create a DataFrame listing every pathway with its connected group.

    Input:
        groups (list): List of sets of pathway IDs, largest first (output of find_connected_groups()).
        names (dict): Maps pathway IDs to pathway names.

    Output:
        pd.DataFrame: Columns GROUP_ID (1 = largest group), GROUP_SIZE, PATHWAY_ID, PATHWAY_NAME.

    Example:
        groups [{A, B}, {C}] -> rows (1, 2, A), (1, 2, B), (2, 1, C)

    Author: Judy Wang
    """
    # creating one row per pathway, sorted by pathway ID within each group
    rows = [
        (group_id, len(group), pathway, names.get(pathway, ""))
        for group_id, group in enumerate(groups, start=1)
        for pathway in sorted(group)
    ]

    return pd.DataFrame(rows, columns=["GROUP_ID", "GROUP_SIZE", "PATHWAY_ID", "PATHWAY_NAME"])


# 4. Feature - Hani Park

"""
Research Question:
How do KEGG pathway overlap rankings differ between raw shared gene counts and the Jaccard index,
and which pathway pairs show the greatest discrepancies?


Background:
KEGG pathways vary significantly in size, which can influence rankings based on the absolute number of shared genes.
Larger pathways may rank highly simply because they contain more genes, potentially masking smaller pathways with a high proportion of shared genes.

The Jaccard index is defined as the size of the intersection of two sets divided by the size of their union, providing a measure of relative gene set similarity.
J(A , B) = |A ∩ B| / |A ∪ B|

By comparing pathway overlap rankings based on raw shared gene counts and the Jaccard index, 
this analysis aims to investigate how the choice of similarity measure affects the ranking of KEGG pathway pairs.
Additionally, pathway pairs will be classified into four groups based on high and low raw overlap and Jaccard similarity to identify distinct patterns of pathway overlap.

Motivation and follow-up use:
Pathway pairs with high Jaccard similarity may represent biologically related processes, even when they share a relatively small number of genes.

Researchers can use these results to identify potentially redundant pathways in pathway enrichment analysis and prioritize pathway pairs for further investigation.

As a follow-up study, gene expression data could be used to investigate whether pathway pairs with high Jaccard similarity exhibit similar expression patterns under different biological conditions.


Functions are developed below.
"""
def calculate_jaccard(genes_a, genes_b):
    """
    Calculate the Jaccard index between two gene sets.

    Input:
        genes_a (set): Genes in the first pathway.
        genes_b (set): Genes in the second pathway.

    Output:
        float: Jaccard similarity between 0 and 1.
            Returns 0.0 if both sets are empty.

    Example:
        genes_a = {"A", "B", "C"}
        genes_b = {"B", "C", "D"}
        Jaccard index = 2 / 4 = 0.5

    Author: Hani Park
    """
    intersection = genes_a & genes_b
    union = genes_a | genes_b

    if len(union) == 0:
        return 0.0

    return len(intersection) / len(union)


def rank_pathways_by_jaccard(pathway_genes):
    """
    Calculate Jaccard indices and rank pathway pairs.
    Exclude overview pathways and pairs with no shared genes.

    Input:
        pathway_genes (dict): Maps pathway IDs to sets of genes.

    Output:
        pd.DataFrame: Pathway pairs, pathway sizes,
            shared gene counts, Jaccard indices,
            and Jaccard ranks.

    Example (hand-worked):
        Pathway A = {A, B, C, D}
        Pathway B = {A, B, E, F}
        Pathway C = {A, B}

        A-B:
            Shared genes = 2
            Jaccard index = 2/6 = 0.3333

        A-C:
            Shared genes = 2
            Jaccard index = 2/4 = 0.5

        B-C:
            Shared genes = 2
            Jaccard index = 2/4 = 0.5

        Expected raw overlap ranks:
            A-B = 1, A-C = 1, B-C = 1

        Expected Jaccard ranks:
            A-C = 1, B-C = 1, A-B = 3

    Author: Hani Park
    """
    # Remove overview pathways
    filtered = {
        pathway: genes for pathway, genes in pathway_genes.items()
        if not is_overview(pathway)
    }

    rows = []

    # Generate all unique pathway pairs
    for pathway1, pathway2 in combinations(sorted(filtered), 2):

        genes_a = filtered[pathway1]
        genes_b = filtered[pathway2]
        shared_count = len(genes_a & genes_b)

        # Exclude pairs without shared genes
        if shared_count == 0:
            continue

        jaccard = calculate_jaccard(genes_a, genes_b)

        rows.append({
            "PATHWAY_ID1": pathway1,
            "PATHWAY_ID2": pathway2,
            "PATHWAY_SIZE1": len(genes_a),
            "PATHWAY_SIZE2": len(genes_b),
            "NUMBER_OF_OVERLAPPING_GENES": shared_count,
            "JACCARD_INDEX": jaccard
        })

    jaccard_df = pd.DataFrame(
        rows,
        columns=[
            "PATHWAY_ID1",
            "PATHWAY_ID2",
            "PATHWAY_SIZE1",
            "PATHWAY_SIZE2",
            "NUMBER_OF_OVERLAPPING_GENES",
            "JACCARD_INDEX"
        ]
    )

    # Sort by Jaccard index
    jaccard_df = jaccard_df.sort_values(
        by=["JACCARD_INDEX", "PATHWAY_ID1", "PATHWAY_ID2"],
        ascending=[False, True, True]
    ).reset_index(drop=True)

    # Assign ranks (1, 2, 2, 4)
    jaccard_df["JACCARD_RANK"] = jaccard_df["JACCARD_INDEX"].rank(ascending=False, method="min").astype(int)

    return jaccard_df


def compare_overlap_rankings(raw_overlap_df, jaccard_df):
    """
    Compare raw overlap ranks and Jaccard ranks.

    Input:
        raw_overlap_df (pd.DataFrame): Crosstalk table
            containing shared gene counts.
        jaccard_df (pd.DataFrame): Pathway pairs ranked
            by Jaccard similarity.

    Output:
        pd.DataFrame: Combined ranking table containing
            raw ranks, Jaccard ranks, signed rank
            differences, and absolute rank differences.
            Sorted by decreasing absolute rank difference.

    Author: Hani Park
    """
    raw_df = raw_overlap_df.copy()

    # Assign raw overlap ranks
    raw_df["RAW_RANK"] = raw_df["NUMBER_OF_OVERLAPPING_GENES"].rank(ascending=False, method="min").astype(int)

    # Merge raw overlap and Jaccard rankings
    comparison_df = raw_df.merge(
        jaccard_df,
        on=["PATHWAY_ID1", "PATHWAY_ID2", "NUMBER_OF_OVERLAPPING_GENES"],
        how="inner", validate="one_to_one"
    )

    # Check whether both rankings contain the same pairs
    if len(comparison_df) != len(raw_df) or len(comparison_df) != len(jaccard_df):
        raise ValueError("Raw overlap and Jaccard pathway pairs do not match.")

    # Calculate rank differences
    comparison_df["RANK_DIFFERENCE"] = comparison_df["RAW_RANK"] - comparison_df["JACCARD_RANK"]
    comparison_df["ABS_RANK_DIFFERENCE"] = comparison_df["RANK_DIFFERENCE"].abs()

    # Sort by the largest discrepancies
    comparison_df = comparison_df.sort_values(by="ABS_RANK_DIFFERENCE", ascending=False).reset_index(drop=True)

    return comparison_df


def classify_overlap_pairs(
    comparison_df,
    quantile=OVERLAP_QUANTILE
):
    """
    Classify pathway pairs into four overlap categories.

    Input:
        comparison_df (pd.DataFrame): Raw overlap and
            Jaccard ranking comparison table.
        quantile (float): Threshold quantile.
            Default is 0.75, corresponding to the upper
            quartile of each similarity metric.
            This threshold identifies relatively high
            overlap values based on the observed distribution
            rather than a fixed absolute cutoff.

    Output:
        pd.DataFrame: Comparison table with an additional
            CATEGORY column.

    Author: Hani Park
    """
    classified_df = comparison_df.copy()

    # Calculate thresholds
    raw_threshold = classified_df[
        "NUMBER_OF_OVERLAPPING_GENES"
    ].quantile(quantile)

    jaccard_threshold = classified_df[
        "JACCARD_INDEX"
    ].quantile(quantile)

    # Create boolean masks
    raw_high = (
        classified_df["NUMBER_OF_OVERLAPPING_GENES"]
        >= raw_threshold
    )

    jaccard_high = (
        classified_df["JACCARD_INDEX"]
        >= jaccard_threshold
    )

    # Define classification conditions
    conditions = [
        raw_high & jaccard_high,
        raw_high & ~jaccard_high,
        ~raw_high & jaccard_high
    ]

    categories = [
        "High Raw / High Jaccard",
        "High Raw / Low Jaccard",
        "Low Raw / High Jaccard"
    ]

    # Assign categories using vectorized operations
    classified_df["CATEGORY"] = np.select(
        conditions,
        categories,
        default="Low Raw / Low Jaccard"
    )

    return classified_df


def plot_rank_comparison(classified_df, output_path):
    """
    Plot raw overlap ranks against Jaccard ranks.

    Input:
        classified_df (pd.DataFrame): Pathway ranking table.
        output_path (str or Path): Path to save the figure.

    Output:
        None: Saves the rank comparison scatter plot.

    Author: Hani Park
    """
    plt.figure(figsize=(7, 7))

    plt.scatter(
        classified_df["RAW_RANK"],
        classified_df["JACCARD_RANK"],
        color="#4292C6",
        s=8,
        alpha=0.4
    )

    max_rank = max(
        classified_df["RAW_RANK"].max(),
        classified_df["JACCARD_RANK"].max()
    )

    plt.plot(
        [1, max_rank],
        [1, max_rank],
        linestyle="--",
        color="black",
        linewidth=1
    )

    plt.xlabel("Raw Overlap Rank")
    plt.ylabel("Jaccard Rank")
    plt.title("Raw Overlap vs. Jaccard Ranking")

    plt.xlim(0, max_rank * 1.02)
    plt.ylim(0, max_rank * 1.02)

    plt.savefig(output_path, dpi=500, bbox_inches="tight")
    plt.close()


def plot_overlap_categories(
    classified_df,
    output_path,
    quantile=OVERLAP_QUANTILE
):
    """
    Plot pathway pairs by overlap category.

    Input:
        classified_df (pd.DataFrame): Classified pathway pairs.
        output_path (str or Path): Path to save the figure.
        quantile (float): Quantile used for classification.
            Default is 0.75, corresponding to the upper quartile.

    Output:
        None: Saves the overlap category scatter plot.

    Author: Hani Park
    """
    colors = {
        "High Raw / High Jaccard": "#E5403D",
        "High Raw / Low Jaccard": "#49E39E",
        "Low Raw / High Jaccard": "#389CDF",
        "Low Raw / Low Jaccard": "#BDBDBD"
    }

    plt.figure(figsize=(8, 7))

    for category, color in colors.items():

        subset = classified_df[
            classified_df["CATEGORY"] == category
        ]

        plt.scatter(
            subset["NUMBER_OF_OVERLAPPING_GENES"],
            subset["JACCARD_INDEX"],
            color=color,
            label=f"{category} (n={len(subset)})",
            s=10,
            alpha=0.6
        )

    raw_threshold = classified_df[
        "NUMBER_OF_OVERLAPPING_GENES"
    ].quantile(quantile)

    jaccard_threshold = classified_df[
        "JACCARD_INDEX"
    ].quantile(quantile)

    plt.axvline(
        raw_threshold,
        color="black",
        linestyle="--",
        linewidth=1
    )

    plt.axhline(
        jaccard_threshold,
        color="black",
        linestyle="--",
        linewidth=1
    )

    plt.xlabel("Number of Overlapping Genes")
    plt.ylabel("Jaccard Index")
    plt.title("KEGG Pathway Overlap Categories")
    plt.legend(fontsize=8)

    plt.savefig(output_path, dpi=500, bbox_inches="tight")
    plt.close()


def plot_comparison(
    classified_df,
    output_dir,
    quantile=OVERLAP_QUANTILE
):
    """
    Generate and save both pathway comparison figures.

    Input:
        classified_df (pd.DataFrame): Classified pathway pairs.
        output_dir (str or Path): Output directory.
        quantile (float): Quantile used for classification.

    Output:
        None: Saves the rank comparison and overlap
            category figures.

    Author: Hani Park
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    plot_rank_comparison(
        classified_df,
        output_dir / RANK_COMPARISON_FILENAME
    )

    plot_overlap_categories(
        classified_df,
        output_dir / OVERLAP_CATEGORIES_FILENAME,
        quantile=quantile
    )

    print("\nSuccessfully saved comparison figures.")


###############################################################################################
###############################################################################################
# 5. Main
def main():
    """
    Run the KEGG crosstalk analysis pipeline and
    save all required and individual feature outputs.

    Input:
        Command-line arguments for the data directory
        and output directory.

    Output:
        None: Saves analysis tables and figures.

    Author: Ian McCue, Judy Wang, Hani Park
    """

# Set up input and output directory paths
    # python3 Team1_Project2.py data_dir out_dir  

    data_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_DATA_DIR
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_OUT_DIR

    # Create directories if they do not exist
    data_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)


# Part A: Data download and merging
    files = download_kegg(data_dir) 

    pathways_dict = read_pathways(files["pathways"])
    genes_dict = read_genes(files["genes"])
    links_df = read_links(files["links"])

    links_df["gene_name"] = links_df["gene_id"].map(genes_dict)
    links_df["pathway_name"] = links_df["pathway_id"].map(pathways_dict)

    df_main = links_df[["gene_id", "gene_name", "pathway_id", "pathway_name"]]

    if df_main.empty:
        raise ValueError("Merged KEGG table is empty. Check the files read in Part A.")

    df_merged = df_main.rename(columns=MERGED_COLUMNS)
    print(df_merged.head())
    df_merged.to_csv(out_dir / MERGED_FILENAME, index=False)
  
# Part B:

    
    ## identifying overlapping genes between pathways

    # reusing the pathway names already read in Part A
    pathway_names = pathways_dict

    # grouping genes by pathway
    genes_of = sets_by(df_main, "pathway_id", "gene_name")

    # finding pairs of pathways with overlapping genes
    pairs = shared_genes(genes_of)

    # creating the crosstalk table
    df_crosstalk = crosstalk_table(pairs, pathway_names)

    # saving the results
    df_crosstalk.to_csv(out_dir / CROSSTALK_FILENAME, index=False)

    print("\nTask 2 - Crosstalk table")
    print(df_crosstalk.head())
    print("Number of pathway pairs:", len(df_crosstalk))


    ## removing overview pathways

    # keeping only pathways that are not overview pathways
    df_filtered = df_main[
        ~df_main["pathway_id"].apply(is_overview)
    ]

    # grouping genes by pathway again
    genes_of_filtered = sets_by(
        df_filtered, "pathway_id", "gene_name"
    )

    # finding overlapping genes after filtering
    pairs_filtered = shared_genes(genes_of_filtered)

    # creating the filtered crosstalk table
    df_crosstalk_filtered = crosstalk_table(
        pairs_filtered, pathway_names
    )

    # saving the filtered results
    df_crosstalk_filtered.to_csv(
        out_dir / CROSSTALK_NO_OVERVIEW_FILENAME, index=False
    )


# Part C: Top genes and plotting

    # Remove overview pathways
    df_main = df_filtered.copy()

    # Rank genes and display the top 5
    ranked_genes = rank_genes(
        df_main,
        out_dir / GENE_RANK_FILENAME
    )

    print("\nTop 5 Ranked Genes:")
    print(ranked_genes.head(5))

    # Create gene-to-pathway dictionary
    pathways_of = (
        df_main.groupby(GENE_ID_COL)[PATHWAY_ID_COL]
        .apply(set)
        .to_dict()
    )


    # Find and save common pathways
    top_genes, common = common_pathways(
        pathways_of,
        ranked_genes,
        out_dir / COMMON_PATHWAYS_FILENAME,
        n_top=N_TOP_GENES
    )

    print("\nSelected Genes:", top_genes)
    print("Common Pathways:", common)

    top3_genes = ranked_genes.head(N_VENN_GENES)

    contents = dict(zip(
        top3_genes[GENE_RANK_COLUMNS[1]],
        top3_genes[GENE_RANK_COLUMNS[0]].map(pathways_of)
    ))

    # Generate and save the Venn diagram
    plot_venn3(
        contents,
        out_dir / VENN_FILENAME
    )


# FEATURES -------------------------------------------------------
# Ian McCue
    ranked_df = gene_link_rank(df_filtered)
    ranked_df.to_csv(out_dir / GENE_LINK_RANK_FILENAME, index=False)

    print("\nTop 5 Disease-Metabolism Linkage Genes:")
    print(ranked_df.head(5))


# Judy Wang

    # building the network without overview pathways
    network = build_pathway_network(
        pairs_filtered,
        min_shared=MIN_SHARED_GENES,
        pathways=genes_of_filtered.keys()
    )

    # finding connected groups with BFS
    groups = find_connected_groups(network)

    # validating BFS results with NetworkX
    if not matches_networkx(network, groups):
        raise ValueError("BFS groups do not match the NetworkX connected components.")
    print("\nBFS results match NetworkX.")

    # summarizing the network (each edge is stored twice, once per pathway)
    num_edges = sum(len(neighbors) for neighbors in network.values()) // 2
    print("\nKEGG Pathway Network Analysis")
    print("Number of pathways:", len(network))
    print("Number of edges:", num_edges)
    print("Number of connected groups:", len(groups))

    # displaying the largest connected groups
    print("\nTop 5 largest connected groups:")
    for i, group in enumerate(groups[:5], start=1):
        print(f"Group {i}: {len(group)} pathways")

    # saving a table of connected groups
    df_groups = groups_table(groups, pathway_names)
    df_groups.to_csv(out_dir / PATHWAY_GROUPS_FILENAME, index=False)


# Hani Park - Individual Feature
    # Calculate Jaccard rankings
    jaccard_df = rank_pathways_by_jaccard(genes_of_filtered)
    jaccard_df.to_csv(out_dir / JACCARD_RANK_FILENAME, index=False)

    # Compare raw overlap and Jaccard rankings
    comparison_df = compare_overlap_rankings(df_crosstalk_filtered, jaccard_df)

    # Classify pathway pairs
    classified_df = classify_overlap_pairs(comparison_df, quantile=OVERLAP_QUANTILE)
    classified_df.to_csv(out_dir / OVERLAP_COMPARISON_FILENAME, index=False)

    # Display the largest rank discrepancies
    print("\nTop 10 Pathway Ranking Discrepancies:")

    print(classified_df[[
        "PATHWAY_NAME1", "PATHWAY_NAME2",
        "NUMBER_OF_OVERLAPPING_GENES", "JACCARD_INDEX",
        "RAW_RANK", "JACCARD_RANK", "RANK_DIFFERENCE"
    ]].head(10))

    # Display category counts
    print("\nOverlap Category Counts:")
    print(classified_df["CATEGORY"].value_counts())

    # Generate figures
    plot_comparison(classified_df, out_dir, quantile=OVERLAP_QUANTILE)


# 6. Tests
# TEST FUNCTIONS -------------------------------------------------------

# Ian McCue - Required Tasks
def test_gene_link_rank():
    """Verify link strength math, deduplication, overview exclusion, and NA filtering."""
    math_and_value_df = pd.DataFrame(
        [
            ["Gene1", "hsa00123"],
            ["Gene1", "hsa00123"],  # duplicate, don't count
            ["Gene1", "hsa00456"],
            ["Gene1", "hsa05678"],
            ["Gene1", "hsa05910"],
            ["Gene2", "hsa01123"],  # overview (01100-01399), don't count
            ["Gene2", "hsa01023"],
            ["Gene2", "hsa00456"],
            ["Gene2", "hsa05123"],
            ["Gene2", "hsa05456"],
            ["Gene2", "hsa05789"],
            ["Gene3", "hsa00123"],  # single-category only, exclude
            [None, "hsa00123"],     # missing gene name, exclude
            ["Gene4", None],        # missing pathway id, exclude
        ],
        columns=["gene_name", "pathway_id"],
    )

    df1 = gene_link_rank(math_and_value_df)

    assert list(df1["gene_symbol"]) == ["Gene2", "Gene1"]
    assert list(df1["link_strength"]) == [6, 4]

# Judy Wang - Required Tasks
def test_sets_by():
    """
    Test grouping genes by pathway and removing duplicates.
 
    Author: Judy Wang
    """
    merged = pd.DataFrame({
        "pathway_id": ["P1", "P1", "P1", "P2", "P2"],
        "gene_name": ["A", "B", "A", "B", "C"]
    })

    result = sets_by(merged, "pathway_id", "gene_name")

    assert result == {
        "P1": {"A", "B"},
        "P2": {"B", "C"}
    }


def test_shared_genes():
    """
    Test identification of shared genes between unique pathway pairs.

    Author: Judy Wang
    """
    genes_of = {
        "P1": {"A", "B", "C"},
        "P2": {"B", "C", "D"},
        "P3": {"E"}
    }

    result = shared_genes(genes_of)

    assert result == {
        ("P1", "P2"): {"B", "C"}
    }


def test_crosstalk_table():
    """
    Test overlapping gene counts, gene ordering, and pathway pair ranking.

    Author: Judy Wang
    """
    pairs = {
        ("P1", "P3"): {"A"},
        ("P1", "P2"): {"C", "A", "B"}
    }

    names = {
        "P1": "Pathway 1",
        "P2": "Pathway 2",
        "P3": "Pathway 3"
    }

    result = crosstalk_table(pairs, names)

    assert list(result.columns) == [
        "PATHWAY_ID1",
        "PATHWAY_NAME1",
        "PATHWAY_ID2",
        "PATHWAY_NAME2",
        "NUMBER_OF_OVERLAPPING_GENES",
        "LIST_OF_OVERLAPPING_GENES"
    ]

    assert list(result["NUMBER_OF_OVERLAPPING_GENES"]) == [3, 1]
    assert list(result["LIST_OF_OVERLAPPING_GENES"]) == ["A;B;C", "A"]
    assert list(result["PATHWAY_ID2"]) == ["P2", "P3"]
    assert list(result["PATHWAY_NAME2"]) == ["Pathway 2", "Pathway 3"]


def test_is_overview():
    """
    Test identification of overview pathways and boundary cases.

    Author: Judy Wang
    """
    assert is_overview("hsa01100")
    assert is_overview("hsa01200")
    assert is_overview("hsa01399")

    assert not is_overview("hsa01099")
    assert not is_overview("hsa01400")
    assert not is_overview("hsa00010")
    assert not is_overview("invalid")


# Judy Wang - Individual Feature
def test_pathway_network():
    """
    Test the pathway network and BFS implementation.

    Author: Judy Wang
    """
    # creating example pathway pairs
    pairs = {
        ("hsa00010", "hsa00020"): {"A", "B", "C", "D", "E"},
        ("hsa00020", "hsa00030"): {"A", "B", "C", "D", "E", "F"},
        ("hsa00030", "hsa00040"): {"A", "B"},
        ("hsa00040", "hsa00050"): {"A", "B", "C", "D", "E"},
        ("hsa00010", "hsa01100"): {"A", "B", "C", "D", "E"}
    }

    pathways = {
        "hsa00010", "hsa00020", "hsa00030",
        "hsa00040", "hsa00050", "hsa00060",
        "hsa01100"
    }

    # building the network
    network = build_pathway_network(
        pairs, min_shared=5, pathways=pathways
    )

    # testing whether edges are correctly created
    assert network["hsa00010"] == {"hsa00020"}

    assert network["hsa00020"] == {
        "hsa00010", "hsa00030"
    }

    # testing whether overview pathways are excluded
    assert "hsa01100" not in network

    # testing whether isolated pathways are included
    assert network["hsa00060"] == set()

    # finding connected groups using BFS
    groups = find_connected_groups(network)

    # expected connected groups
    expected = [
        {"hsa00010", "hsa00020", "hsa00030"},
        {"hsa00040", "hsa00050"},
        {"hsa00060"}
    ]

    assert groups == expected

    # comparing the results with NetworkX
    assert matches_networkx(network, groups)

    # a wrong grouping should not match NetworkX
    assert not matches_networkx(network, [{"hsa00010"}, {"hsa00020", "hsa00030"}])

    print("All pathway network tests passed.")


def test_groups_table():
    """
    Test the table of connected groups: one row per pathway, group IDs by size, names filled in.

    Author: Judy Wang
    """
    groups = [{"P2", "P1"}, {"P3"}]
    names = {"P1": "Pathway 1", "P2": "Pathway 2"}

    result = groups_table(groups, names)

    assert list(result.columns) == ["GROUP_ID", "GROUP_SIZE", "PATHWAY_ID", "PATHWAY_NAME"]
    assert list(result["GROUP_ID"]) == [1, 1, 2]
    assert list(result["GROUP_SIZE"]) == [2, 2, 1]
    assert list(result["PATHWAY_ID"]) == ["P1", "P2", "P3"]
    assert list(result["PATHWAY_NAME"]) == ["Pathway 1", "Pathway 2", ""]

# Hani Park - Required Tasks
def test_rank_genes(tmp_path):
    """
    Test unique pathway counts, sorting, and tied ranks.

    Author: Hani Park
    """
    merged = pd.DataFrame({
        "gene_id": ["g1", "g1", "g1", "g1", "g3", "g3", "g2", "g2", "g4"],
        "gene_name": ["A", "A", "A", "A", "C", "C", "B", "B", "D"],
        "pathway_id": ["P1", "P2", "P3", "P3", "P2", "P3", "P1", "P2", "P1"]
    })

    output_path = tmp_path / GENE_RANK_FILENAME
    result = rank_genes(merged, output_path)

    # Expected pathway counts: A = 3, B = 2, C = 2, D = 1
    # Duplicate pathways should not be counted.
    # Expected ranks: 1, 2, 2, 4
    assert list(result.columns) == ["GENE_ID", "GENE_SYMBOL", "NUMBER_OF_PATHWAYS", "RANK"]
    assert list(result["GENE_ID"]) == ["g1", "g2", "g3", "g4"]
    assert list(result["GENE_SYMBOL"]) == ["A", "B", "C", "D"]
    assert list(result["NUMBER_OF_PATHWAYS"]) == [3, 2, 2, 1]
    assert list(result["RANK"]) == [1, 2, 2, 4]

    # Check the saved CSV file
    assert output_path.exists()
    pd.testing.assert_frame_equal(result, pd.read_csv(output_path))


def test_common_pathways(tmp_path):
    """
    Test common pathway identification and fallback from four genes to three genes.

    Author: Hani Park
    """
    pathways_of = {
        "g1": {"P1", "P2", "P3"},
        "g2": {"P1", "P2", "P4"},
        "g3": {"P1", "P3"},
        "g4": {"P5"}
    }

    ranked_genes = pd.DataFrame({
        "GENE_ID": ["g1", "g2", "g3", "g4"],
        "GENE_SYMBOL": ["A", "B", "C", "D"],
        "NUMBER_OF_PATHWAYS": [3, 3, 2, 1],
        "RANK": [1, 1, 3, 4]
    })

    output_path = tmp_path / COMMON_PATHWAYS_FILENAME
    top_genes, common = common_pathways(pathways_of, ranked_genes, output_path, n_top=4)

    # Expected: no common pathways among all four genes.
    # The top three genes share P1.
    assert top_genes == ["g1", "g2", "g3"]
    assert common == ["P1"]

    # Check the saved TXT file
    assert output_path.exists()
    saved_text = output_path.read_text()

    assert "Top 3 Genes:" in saved_text
    assert "g1 (A)" in saved_text
    assert "g2 (B)" in saved_text
    assert "g3 (C)" in saved_text
    assert "g4 (D)" not in saved_text
    assert "Common Pathways:\nP1\n" in saved_text


def test_plot_venn3(tmp_path):
    """
    Test whether the Venn diagram is saved correctly.

    Author: Hani Park
    """
    contents = {
        "A": {"P1", "P2", "P3", "P4"},
        "B": {"P2", "P3", "P5", "P6"},
        "C": {"P3", "P4", "P6", "P7"}
    }

    output_path = tmp_path / VENN_FILENAME

    # Expected: P3 is shared by all three genes.
    # Each of the seven Venn regions contains one pathway.
    plot_venn3(contents, output_path)

    # Check whether the output file exists and is not empty
    assert output_path.exists()
    assert output_path.stat().st_size > 0


# Hani Park - Individual Feature
def test_calculate_jaccard():
    """
    Test Jaccard similarity using hand-worked examples.

    Author: Hani Park
    """
    # Intersection = 2, union = 4
    # Jaccard = 2 / 4 = 0.5
    assert calculate_jaccard(
        {"A", "B", "C"}, {"B", "C", "D"}
    ) == 0.5

    # Identical sets: 2 / 2 = 1.0
    assert calculate_jaccard(
        {"A", "B"}, {"A", "B"}
    ) == 1.0

    # Disjoint sets: 0 / 4 = 0.0
    assert calculate_jaccard(
        {"A", "B"}, {"C", "D"}
    ) == 0.0

    # Both sets empty: defined as 0.0
    assert calculate_jaccard(set(), set()) == 0.0


def test_overlap_rankings():
    """
    Test Jaccard rankings, overview exclusion,
    and rank differences using hand-worked examples.

    Author: Hani Park
    """
    pathway_genes = {
        "hsa00010": {"A", "B", "C", "D"},
        "hsa00020": {"A", "B", "E", "F"},
        "hsa00030": {"A", "B"},
        "hsa01100": {"A", "B", "C", "D", "E"}
    }

    jaccard_df = rank_pathways_by_jaccard(pathway_genes)

    # A-B: Jaccard = 2/6, rank = 3
    # A-C: Jaccard = 2/4, rank = 1
    # B-C: Jaccard = 2/4, rank = 1
    # All pairs share two genes, so raw ranks = 1, 1, 1

    assert len(jaccard_df) == 3

    assert "hsa01100" not in jaccard_df["PATHWAY_ID1"].values
    assert "hsa01100" not in jaccard_df["PATHWAY_ID2"].values

    np.testing.assert_allclose(
        jaccard_df["JACCARD_INDEX"],
        [0.5, 0.5, 2 / 6]
    )

    assert list(jaccard_df["JACCARD_RANK"]) == [1, 1, 3]

    # Independently construct the expected raw overlap table
    raw_df = pd.DataFrame({
        "PATHWAY_ID1": ["hsa00010", "hsa00010", "hsa00020"],
        "PATHWAY_ID2": ["hsa00020", "hsa00030", "hsa00030"],
        "NUMBER_OF_OVERLAPPING_GENES": [2, 2, 2]
    })

    comparison_df = compare_overlap_rankings(
        raw_df, jaccard_df
    )

    # Rank difference = raw rank - Jaccard rank
    # A-B: 1 - 3 = -2
    # A-C: 1 - 1 = 0
    # B-C: 1 - 1 = 0

    assert len(comparison_df) == 3
    assert list(comparison_df["RAW_RANK"]) == [1, 1, 1]
    assert list(comparison_df["RANK_DIFFERENCE"]) == [-2, 0, 0]
    assert list(comparison_df["ABS_RANK_DIFFERENCE"]) == [2, 0, 0]


def test_classify_overlap_pairs():
    """
    Test all four overlap categories using
    hand-worked quantile thresholds.

    Author: Hani Park
    """
    comparison_df = pd.DataFrame({
        "NUMBER_OF_OVERLAPPING_GENES": [10, 10, 2, 2],
        "JACCARD_INDEX": [0.8, 0.1, 0.8, 0.1]
    })

    result = classify_overlap_pairs(
        comparison_df,
        quantile=0.75
    )

    # Sorted raw counts: [2, 2, 10, 10]
    # 75th percentile = 10
    #
    # Sorted Jaccard indices: [0.1, 0.1, 0.8, 0.8]
    # 75th percentile = 0.8
    #
    # Values >= the threshold are classified as high.

    expected = [
        "High Raw / High Jaccard",
        "High Raw / Low Jaccard",
        "Low Raw / High Jaccard",
        "Low Raw / Low Jaccard"
    ]

    assert list(result["CATEGORY"]) == expected

if __name__ == "__main__":
    main()

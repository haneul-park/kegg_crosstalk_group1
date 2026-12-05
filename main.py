##############################################################################################
# Necessary imports (bioinf575 kernel compatabile)
import urllib.request
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
###############################################################################################
# Additional dependency (not included in bioinf575 environment)
# conda install -c conda-forge matplotlib-venn
from matplotlib_venn import venn3
###############################################################################################
# Ian McCue Contributions (Task A)

def download_kegg(data_dir):
    """
    Download KEGG data files 

    Parameters:
    data_dir (str): The directory where KEGG data files will be downloaded.
    """
    if data_dir is None:
        raise ValueError("data_dir cannot be empty. Please provide a valid directory path.") #Provides clear guidance on a common error of forgotten input. 

    data_dir = Path(data_dir) #Creating data_dir as a Path object avoids extra code and easier manipulation of downloaded files
    data_dir.mkdir(parents=True, exist_ok=True) #Prevents direcotry over writing and saves user need to create the directory manually.
    
    end_points = [
        ("pathways.tsv", "https://rest.kegg.jp/list/pathway/hsa"),
        ("links.tsv",    "https://rest.kegg.jp/link/pathway/hsa"), 
        ("genes.tsv",    "https://rest.kegg.jp/list/hsa")
    ] #Created as a tuple instead of dictionary to make writing the for loop slightly easier. 

    for file_name, url in end_points:
        file_path = data_dir / file_name
        if file_path.exists():
            print(f"{file_name} already exists. Skipping download.")
        else:
            urllib.request.urlretrieve(url, file_path)  # Standard library handles Path objects natively
            print(f"Successfully downloaded {file_name} to {file_path}.")

    pathways_file = data_dir / "pathways.tsv"
    links_file = data_dir / "links.tsv"
    genes_file = data_dir / "genes.tsv"

    return {"pathways": pathways_file, "links": links_file, "genes": genes_file} #Nested the directory inside a dictionary for easier calling in functoins and main 

def parse_gene_symbols(gene_name):
    """
    Parse gene symbols from the KEGG genes.tsv file.

    Parameters:
    gene_name (str): The name of the gene to parse.

    Returns:
    primary_gene_name: A string of the primary (first) gene name in gene.tsv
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
    data_dir (str): The directory where KEGG data files are located.

    Returns:
    pd.DataFrame: A DataFrame containing the genes data.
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
    data_dir (str): The directory where KEGG data files are located.

    Returns:
    pd.DataFrame: A DataFrame containing the pathways data.
    """
    pathways = Path(pathways)
    if not pathways.exists():
            raise ValueError(f"{pathways} does not exist. Check download_kegg function to ensure genes.tsv is downloaded correctly.") 
    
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
    data_dir (str): The directory where KEGG data files are located.

    Returns:
    pd.DataFrame: A DataFrame containing the links data.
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
# Judy Wang Contributions (Task B)


from itertools import combinations

def sets_by(merged, key, values):
    """
    Group a DataFrame by key and return a dictionary of sets.

    Parameters:
    merged (pd.DataFrame): DataFrame containing KEGG data.
    key (str): Column to group by.
    values (str): Column containing values to collect.

    Returns:
    dict: Dictionary mapping each key (pathway) to a set of values (genes).
    """

    # removing rows with missing values
    merged = merged.dropna(subset=[key, values])

    # grouping by key and collecting values into sets
    grouped = merged.groupby(key)[values].apply(set)

    return grouped.to_dict()


def shared_genes(genes_of):
    """
    Find pairs of pathways that share at least one gene.

    Parameters:
    genes_of (dict): Dictionary mapping pathway IDs to gene sets.

    Returns:
    dict: Dictionary mapping pathway pairs to shared gene sets.
    """

    pairs = {}

    # generating all unique pairs of pathways
    for pathway1, pathway2 in combinations(sorted(genes_of), 2):

        # finding genes shared by both pathways
        overlap = genes_of[pathway1] & genes_of[pathway2]

        # keeping pairs with at least one shared gene
        if len(overlap) != 0:
            pairs[(pathway1, pathway2)] = overlap

    return pairs


def crosstalk_table(pairs, names):
    """
    Create a DataFrame summarizing overlapping genes between pathways.

    Parameters:
    pairs (dict): Dictionary mapping pathway pairs to shared genes.
    names (dict): Dictionary mapping pathway IDs to pathway names.

    Returns:
    pd.DataFrame: Crosstalk table sorted by number of overlapping genes.
    """

    rows = []

    # looping through each pair of pathways
    for (pathway1, pathway2), genes in pairs.items():

        # adding pathway information and overlapping genes
        rows.append({
            "PATHWAY_ID1": pathway1,
            "PATHWAY_NAME1": names.get(pathway1, ""),
            "PATHWAY_ID2": pathway2,
            "PATHWAY_NAME2": names.get(pathway2, ""),
            "NUMBER_OF_OVERLAPPING_GENES": len(genes),
            "LIST_OF_OVERLAPPING_GENES": ";".join(sorted(genes))
        })

    # converting rows into a DataFrame
    df = pd.DataFrame(rows, columns=[
        "PATHWAY_ID1",
        "PATHWAY_NAME1",
        "PATHWAY_ID2",
        "PATHWAY_NAME2",
        "NUMBER_OF_OVERLAPPING_GENES",
        "LIST_OF_OVERLAPPING_GENES"
    ])

    # sorting by decreasing number of overlapping genes
    df = df.sort_values(
        by=["NUMBER_OF_OVERLAPPING_GENES", "PATHWAY_ID1", "PATHWAY_ID2"],
        ascending=[False, True, True]
    )

    return df.reset_index(drop=True)


def is_overview(pathway_id):
    """
    Check whether a pathway is an overview pathway.

    Overview pathways have IDs from hsa01100 to hsa01399.

    Parameters:
    pathway_id (str): KEGG pathway ID.

    Returns:
    bool: True if overview pathway, False otherwise.
    """

    # removing the hsa prefix
    if not pathway_id.startswith("hsa"):
        return False

    number = pathway_id[3:]

    # checking whether the ID is in the overview range
    if not number.isdigit():
        return False

    return 1100 <= int(number) <= 1399


###############################################################################################
###############################################################################################
# Hani Park Contributions (Task C)

# Task 4 - Top genes 
def rank_genes(merged):
    """
    Save KEGG_gene_rank.csv with GENE_ID, GENE_SYMBOL, NUMBER_OF_PATHWAYS, RANK, largest first. 
    Equal numbers share a rank (1, 2, 2, 4); for the top 4, break ties by symbol. 

    Input:
        merged (pd.DataFrame): Merged KEGG data containing gene_id, gene_name, and pathway_id.

    Output:
        gene_pathway_counts (pd.DataFrame): Gene rankings with GENE_ID, GENE_SYMBOL, NUMBER_OF_PATHWAYS, and RANK.
        Saves KEGG_gene_rank.csv.
    """
    # Count unique pathways for each gene
    gene_pathway_counts = (merged.groupby(
        ["gene_id", "gene_name"])["pathway_id"].nunique().reset_index(name = "NUMBER_OF_PATHWAYS")
    )

    # Sort genes by pathway count (descending) and gene symbol (ascending)
    gene_pathway_counts = gene_pathway_counts.sort_values(
        by = ["NUMBER_OF_PATHWAYS", "gene_name"], 
        ascending = [False, True]
    ).reset_index(drop=True)

    # Assign ranks (1, 2, 2, 4)
    gene_pathway_counts["RANK"] = gene_pathway_counts["NUMBER_OF_PATHWAYS"].rank(
        ascending = False, method = "min"
    ).astype(int)

    # Rename and reorder columns
    gene_pathway_counts = gene_pathway_counts.rename(
        columns = {"gene_id" : "GENE_ID", "gene_name" : "GENE_SYMBOL"}
    )
    
    gene_pathway_counts = gene_pathway_counts[["GENE_ID", "GENE_SYMBOL", "NUMBER_OF_PATHWAYS", "RANK"]]

    # Save CSV and return DataFrame
    gene_pathway_counts.to_csv("data/KEGG_gene_rank.csv", index = False)
    print(f"\nSuccessfully saved 'KEGG_gene_rank.csv'.")

    return gene_pathway_counts


def common_pathways(pathways_of, ranked_genes, n_top=4):
    """
    Find the pathways that all the top 4 genes are in (if none, the top 3, then the top 2); 
    save the genes and the pathways to KEGG_top_genes_common_pathways.txt.

    Input:
        pathways_of (dict): Maps gene IDs to sets of pathway IDs.
        ranked_genes (pd.DataFrame): Gene ranking results returned by rank_genes().
        n_top (int): Initial number of top genes to consider. Default is 4.

    Output:
        top_genes (list): Selected gene IDs.
        common_pathway (list): Shared pathway IDs.
        Saves KEGG_top_genes_common_pathways.txt.
    """
    for n in range(n_top, 1, -1):
        # Select the top n genes
        top_genes = ranked_genes.head(n)["GENE_ID"]

        # Initialize common pathways using the first gene
        common_pathway = set(pathways_of[top_genes.iloc[0]])

        # Find pathways shared by all selected genes
        for gene in top_genes:
            gene_pathways = pathways_of[gene]
            common_pathway = common_pathway.intersection(gene_pathways)

        # Stop if common pathways are found
        if common_pathway:
            break

    # Save selected genes and common pathways to TXT
    with open("data/KEGG_top_genes_common_pathways.txt", "w") as f:
        f.write(f"Top {len(top_genes)} Genes:\n")

        for gene in top_genes:
            symbol = ranked_genes.loc[ranked_genes["GENE_ID"] == gene, "GENE_SYMBOL"].iloc[0]
            f.write(f"{gene} ({symbol})\n")

        f.write("\nCommon Pathways:\n")

        if common_pathway:
            for pathway in sorted(common_pathway):
                f.write(f"{pathway}\n")
                
        else:
            f.write("No common pathways found.\n")

    print("\nSuccessfully saved 'KEGG_top_genes_common_pathways.txt'.")

    return list(top_genes), sorted(common_pathway)


# Task 5 - Plot
def plot_venn3(contents, path):
    """
    A Venn diagram of the pathways of the top 3 genes (matplotlib-venn, venn3).
    Save KEGG_top3_genes_venn.png.

    Input:
        contents (dict): Maps gene symbols to sets of pathway IDs.
        path (str): Path to save the Venn diagram.

    Output:
        None: Saves KEGG_top3_genes_venn.png.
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

    plt.savefig(path, dpi = 500, bbox_inches = "tight")
    plt.close()

    print("\nSuccessfully saved 'KEGG_top3_genes_venn.png'.")


###############################################################################################
###############################################################################################
# Individual Features

# Ian McCue
"""
Research Question: What metabolic genes across all disease categories act as signalling hubs?

Background: Certain genes play larger roles than others in a multitude of diseases. Understanding which candidates play a larger role across disease types
is vital knowledge for pan-therapeutic strategies in the clinic. A signalling hub in the KEGG dataset is defined as the combination of links per metabolic pathway and disease pathway,
mathematically defined as the multiplicative sum of the number of pathways in both sets. Computing and ranking the number of genes by total links produces an indexable list of all major genes
and their potential as broad treatment avenues for all known KEGG disease signalling pathways.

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


def gene_link_rank_test():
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



# Judy Wang

"""
Research Question:
Which KEGG pathways are part of the same groups based on their shared genes and which groups contain the largest number of pathways?

Background:
KEGG pathways often share genes meaning that different biological processes may be interconnected. The original analysis finds pairs 
of pathways that share genes but does not look at how multiple pathways are connected within larger networks.
I will represent KEGG pathways as a network with each pathway represented by a note and with an edge that connects two pathways if they 
share at least 5 genes. We will exclude overview pathways (hsa01100-hsa01399).
I will implement breadth-first search (BFS) to identify connected groups, or groups of pathways that are connected directly or 
indirectly. I will then compare our results with NetworkX to validate the implementation.
"""

from collections import deque
import networkx as nx

def build_pathway_network(pairs, min_shared = 5, pathways = None):
    """
    Build a network of KEGG pathways based on shared genes.

    Input:
        pairs (dict): Maps pathway pairs to sets of shared genes.
        min_shared (int): Minimum shared genes required for an edge.
        pathways (iterable): All pathway IDs to include as nodes, including isolated pathways.

    Output:
        network (dict): Maps each pathway ID to a set of connected pathway IDs.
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

        # connecting pathways that share at least 5 genes
        if len(genes) >= min_shared:
            network[pathway1].add(pathway2)
            network[pathway2].add(pathway1)

    return network


def find_connected_groups(network):
    """
    Identify connected groups of pathways using BFS.

    Input:
        network (dict): Maps each pathway to its connected pathways.

    Output:
        groups (list): List of sets of pathway IDs, sorted by group size (largest first).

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


def test_pathway_network():
    """
    Test the pathway network and BFS implementation.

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
    graph = nx.Graph(network)

    nx_groups = list(nx.connected_components(graph))

    assert {frozenset(c) for c in groups} == {
        frozenset(c) for c in nx_groups
    }

    print("All pathway network tests passed.")


# Hani Park 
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
Additionally, pathway pairs will be classified into four groups based on high and low raw overlap and Jaccard index to distinct patterns of pathway overlap.


Functions are developed below.
"""
def calculate_jaccard(genes_a, genes_b):
    """
    Calculate the Jaccard index between two gene sets. 

    Input: 
        genes_a (set): Gene IDs belonging to pathway A.
        genes_b (set): Gene IDs belonging to pathway B.

    Output:
        float: Jaccard index between the two gene sets.    
    """
    pass


def rank_pathways_by_jaccard(pathway_genes):
    """
    Use the calculate_jaccard function to get Jaccard indices for all pathway pairs
    and rank them in descending order. 
    Get rid of hsa01100 – hsa01399 pathways as we did before.

    Input: 
        pathway_genes (dict): Maps pathway IDs to sets of gene IDs. 

    Output:
        jaccard_df (pd.DataFrame): Pathway pairs ranked by Jaccard index, 
        containing pathway IDs, shared gene counts, Jaccard indices, and Jaccard ranks.
    """
    pass


def compare_overlap_rankings(raw_overlap_df, jaccard_df):
    """
    Compare pathway pair rankings based on raw shared gene counts and Jaccard indices.

    Input:
        raw_overlap_df (pd.DataFrame): Pathway pairs ranked by the number of shared genes (Task 3)
        jaccard_df (pd.DataFrame): Pathway pairs ranked by Jaccard index.

    Output:
        comparison_df (pd.DataFrame):  Pathway pairs with raw overlap ranks, Jaccard ranks, and rank differences.
    """
    pass


def classify_overlap_pairs(comparison_df):
    """
    Classify pathway pairs into four groups based on raw shared gene counts and Jaccard indices.
    High values are defined as the top 25% of pathway pairs for each metric.

    Input:
        comparison_df (pd.DataFrame): Pathway pairs with raw shared gene counts, Jaccard indices, and rankings.

    Output:
        classified_df (pd.DataFrame): Pathway pairs assigned to one of four categories:
            - High Raw / High Jaccard
            - High Raw / Low Jaccard
            - Low Raw / High Jaccard
            - Low Raw / Low Jaccard
    """
    pass


def plot_comparison(classified_df, output_dir):
    """
    Visualize differences between raw overlap and Jaccard index for KEGG pathway pairs.

    Create two scatter plots:
        1. Raw overlap rank vs. Jaccard rank.
        2. Raw shared gene count vs. Jaccard index, with four High/Low categories.

    Input:
        classified_df (pd.DataFrame): Pathway pairs with overlap metrics, rankings, and categories.
        output_dir (str): Directory to save the figures.

    Output:
        None
    """
    pass


###############################################################################################
###############################################################################################
# Main
def main():
    """
    """
# Part A: Data download and merging
    files = download_kegg("data") 

    pathways_dict = read_pathways(files["pathways"])
    genes_dict = read_genes(files["genes"])
    links_df = read_links(files["links"])

    links_df["gene_name"] = links_df["gene_id"].map(genes_dict)
    links_df["pathway_name"] = links_df["pathway_id"].map(pathways_dict)

    df_main = links_df[["gene_id", "gene_name", "pathway_id", "pathway_name"]]

    print(df_main.head())  #Quick Sanity check 
    df_main.to_csv("data/kegg_master.csv", index=False) #Full data frame is sometimes easier to visualize than the terminal 

    if df_main.empty:
        raise ValueError(f"{df_main} Part A failure. Check this section for relevant errors.")  #Makes it easier to let you guys know if I need to fix something :) 

  
# Part B:

    
    ## identifying overlapping genes between pathways

    # creating a dictionary of pathway names
    pathway_names = read_pathways(files["pathways"])

    # grouping genes by pathway
    genes_of = sets_by(df_main, "pathway_id", "gene_name")

    # finding pairs of pathways with overlapping genes
    pairs = shared_genes(genes_of)

    # creating the crosstalk table
    df_crosstalk = crosstalk_table(pairs, pathway_names)

    # saving the results
    df_crosstalk.to_csv("data/KEGG_crosstalk.csv", index=False)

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
        "data/KEGG_crosstalk_no_overview.csv", index=False
    )


# Part C: Top genes and plotting
    # Remove overview pathways
    df_main = df_main[~df_main["pathway_id"].str[3:].astype(int).between(1100, 1399)].copy()

    # Rank genes and display the top 5
    ranked_genes = rank_genes(df_main)
    print("\nTop 5 Ranked Genes:")
    print(ranked_genes.head(5)) 

    # Create gene-to-pathway dictionary
    pathways_of = df_main.groupby("gene_id")["pathway_id"].apply(set).to_dict()

    # Find and save common pathways
    top_genes, common = common_pathways(pathways_of, ranked_genes)

    print("\nSelected Genes:", top_genes)
    print("Common Pathways:", common)

    # Select the top 3 genes and map each gene symbol to its set of pathways
    top3_genes = ranked_genes.head(3)
    contents = {}

    for index, row in top3_genes.iterrows():
        gene_id = row["GENE_ID"]
        gene_symbol = row["GENE_SYMBOL"]
        contents[gene_symbol] = pathways_of[gene_id]

    # Generate and save the Venn diagram figure
    plot_venn3(contents, "data/KEGG_top3_genes_venn.png")

# FEATURES -------------------------------------------------------
# Ian McCue
    gene_link_rank_test()
    ranked_df = gene_link_rank(df_filtered)
    ranked_df.to_csv("data/ranked KEGG genes links to metabolism.csv", index=False)

    print("\nTop 5 Disease-Metabolism Linkage Genes:")
    print(ranked_df.head(5))


# Judy Wang
    test_pathway_network()

    # building the network without overview pathways
    network = build_pathway_network(
        pairs_filtered,
        min_shared=5,
        pathways=genes_of_filtered.keys()
    )

    # finding connected groups
    groups = find_connected_groups(network)

    # validating BFS results with NetworkX
    graph = nx.Graph(network)
    nx_groups = list(nx.connected_components(graph))

    assert {frozenset(c) for c in groups} == {
        frozenset(c) for c in nx_groups
    }

    print("\nBFS results match NetworkX.")

    # summarizing the network
    print("\nKEGG Pathway Network Analysis")
    print("Number of pathways:", len(network))
    print("Number of edges:", graph.number_of_edges())
    print("Number of connected groups:", len(groups))

    # displaying the largest connected groups
    print("\nTop 5 largest connected groups:")

    for i, group in enumerate(groups[:5], start=1):
        print(f"Group {i}: {len(group)} pathways")

    # creating a table of connected groups
    rows = []

    for i, group in enumerate(groups, start=1):
        for pathway in sorted(group):
            rows.append({
                "GROUP_ID": i,
                "GROUP_SIZE": len(group),
                "PATHWAY_ID": pathway,
                "PATHWAY_NAME": pathway_names.get(pathway, "")
            })

    df_groups = pd.DataFrame(rows)

    # saving connected group results
    df_groups.to_csv(
        "data/KEGG_pathway_groups.csv", index=False
    )

if __name__ == "__main__":
    main()
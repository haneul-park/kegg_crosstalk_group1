##############################################################################################
# Necessary imports (bioinf575 kernel compatabile)
import urllib.request
from pathlib import Path
import pandas as pd
###############################################################################################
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
#Judy Wang Contributions (Task B)
###############################################################################################
###############################################################################################
#Hani Park Contributions (Task C)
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

if __name__ == "__main__":
    main()

# domain-to-gene-extract
import gzip, os, shutil, subprocess, tempfile, urllib.request
from pathlib import Path
import pandas as pd
import pyhmmer
from pyhmmer.easel import SequenceFile, Alphabet
from pyhmmer.plan7 import HMMFile

# ======================== SETTINGS ========================
FASTA   = Path(r"C:\Users\ZS LAPTOP MART\Desktop\Melon\DHL92_pep_v4.fa")
WORKDIR = Path(r"C:\melon_work")
PFAMS   = ["PF03552", "PF00535"]      # Cellulose_synt, Glycos_transf_2
EVALUE  = 1e-5
MIN_COV = 70.0
CPUS    = 0
PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
FASTA_EXT = (".fa", ".faa", ".fasta", ".pep", ".fa.gz", ".faa.gz", ".fasta.gz", ".gz")
# ==========================================================

def txt(x):
    return x.decode() if isinstance(x, bytes) else str(x)

# ---- 0. Writable work folder ----
def make_workdir(d):
    for cand in (d, Path(tempfile.gettempdir()) / "melon_work"):
        try:
            cand.mkdir(parents=True, exist_ok=True)
            t = cand / "_test.txt"
            t.write_text("ok")
            t.unlink()
            return cand
        except Exception as e:
            print(f"Cannot write in {cand}: {e}")
    raise SystemExit("No writable folder found. Run the terminal as Administrator.")

WORK = make_workdir(WORKDIR)
print("Work folder:", WORK)

# ---- 1. Locate the FASTA file ----
def pick_with_dialog():
    try:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk(); root.withdraw(); root.attributes("-topmost", True)
        f = filedialog.askopenfilename(
            title="Select DHL92_pep_v4.fa",
            filetypes=[("FASTA", "*.fa *.faa *.fasta *.pep *.gz"), ("All files", "*.*")])
        root.destroy()
        return Path(f) if f else None
    except Exception as e:
        print("File picker not available:", e)
        return None

def find_fasta(p):
    if p.is_dir():
        print(f"{p} is a FOLDER, searching inside for the FASTA file...")
        hits = [x for x in p.rglob("*") if x.is_file() and x.name.lower().endswith(FASTA_EXT)]
        if hits:
            hits.sort(key=lambda x: x.stat().st_size, reverse=True)
            print("Found:", hits[0])
            return hits[0]
        print("No FASTA file inside that folder.")
        return None
    if p.is_file():
        return p
    print("Path does not exist:", p)
    return None

def safe_copy(src, dst):
    try:
        shutil.copyfile(src, dst)
        return True
    except PermissionError as e:
        print("Python copy denied:", e)
    except Exception as e:
        print("Python copy failed:", e)
    # fallback: Windows copy command
    r = subprocess.run(["cmd", "/c", "copy", "/y", str(src), str(dst)],
                       capture_output=True, text=True)
    if r.returncode == 0 and Path(dst).exists() and Path(dst).stat().st_size > 0:
        return True
    print("Windows copy failed:", (r.stdout + r.stderr).strip())
    return False

src = find_fasta(FASTA)
local = None
for attempt in range(3):
    if src is None:
        print("Please select the FASTA file in the dialog...")
        src = pick_with_dialog()
        if src is not None and src.is_dir():
            src = find_fasta(src)
        if src is None:
            break
    local = WORK / ("input" + (".gz" if src.name.lower().endswith(".gz") else ".fa"))
    if safe_copy(src, local):
        break
    print("\nThis file cannot be read. Pick a different copy (e.g. one you copied to C:\\melon).")
    src, local = None, None

if local is None:
    raise SystemExit(
        "\nSTILL DENIED. Do this:\n"
        " 1) Close every program that may have the file open (Excel, Notepad++, viewers).\n"
        " 2) Right-click the file > Properties > tick 'Unblock' (if shown) > Security: give your user 'Read'.\n"
        " 3) If the folder is on OneDrive, right-click > 'Always keep on this device'.\n"
        " 4) Windows Security > Ransomware protection > Controlled folder access: turn off or allow Python.\n"
        " 5) Copy the file to C:\\melon\\ by hand (Explorer) and run again, choosing that copy.")

# ---- 2. Clean the FASTA ----
opener = gzip.open if local.suffix == ".gz" else open
clean = WORK / "proteins_clean.fa"
n_seq = 0
with opener(local, "rt", errors="replace") as fin, open(clean, "w") as fout:
    for line in fin:
        line = line.strip()
        if line.startswith(">"):
            n_seq += 1
            fout.write(line + "\n")
        elif line:
            fout.write(line.replace("*", "").replace(".", "") + "\n")
if n_seq == 0:
    raise ValueError("The selected file is not a protein FASTA (no '>' headers).")
print(f"Proteins in FASTA: {n_seq}")

# ---- 3. Download Pfam-A (once) ----
pfam_db, pfam_gz = WORK / "Pfam-A.hmm", WORK / "Pfam-A.hmm.gz"
if not pfam_db.exists():
    def progress(b, s, total):
        if total > 0 and b % 500 == 0:
            print(f"  downloaded {min(100, b * s * 100 // total)}%", end="\r")
    print("Downloading Pfam-A.hmm.gz (large, please wait)...")
    urllib.request.urlretrieve(PFAM_URL, pfam_gz, progress)
    print("\nUnpacking...")
    with gzip.open(pfam_gz, "rb") as s, open(pfam_db, "wb") as t:
        shutil.copyfileobj(s, t, 1024 * 1024)
print("Pfam-A.hmm ready.")

# ---- 4. Extract the two profiles ----
found, block, acc = {}, [], None
with open(pfam_db, encoding="utf-8", errors="replace") as f:
    for line in f:
        block.append(line)
        if line.startswith("ACC"):
            acc = line.split()[1].split(".")[0]
        elif line.startswith("//"):
            if acc in PFAMS:
                found[acc] = block
            block, acc = [], None
for p in PFAMS:
    if p not in found:
        raise KeyError(f"{p} not found in Pfam-A.hmm")
    (WORK / f"{p}.hmm").write_text("".join(found[p]), encoding="utf-8")
print("Profiles extracted:", ", ".join(PFAMS))

# ---- 5. hmmsearch (pyhmmer) ----
with SequenceFile(str(clean), digital=True, alphabet=Alphabet.amino()) as sf:
    sequences = sf.read_block()

rows = []
for p in PFAMS:
    with HMMFile(str(WORK / f"{p}.hmm")) as hf:
        hmms = list(hf)
    for top_hits in pyhmmer.hmmsearch(hmms, sequences, cpus=CPUS, E=EVALUE, domE=EVALUE):
        for hit in top_hits:
            if hit.evalue > EVALUE:
                continue
            for dom in hit.domains:
                aln = dom.alignment
                cov = (aln.hmm_to - aln.hmm_from + 1) / aln.hmm_length * 100
                if dom.i_evalue <= EVALUE and cov >= MIN_COV:
                    rows.append({
                        "Protein_ID": txt(hit.name), "Protein_length": aln.target_length,
                        "Pfam_ID": p, "E_value": dom.i_evalue, "Score": dom.score,
                        "HMM_length": aln.hmm_length, "HMM_start": aln.hmm_from,
                        "HMM_end": aln.hmm_to, "Protein_start": aln.target_from,
                        "Protein_end": aln.target_to, "Coverage_percent": round(cov, 2)})
    print("Search finished:", p)

# ---- 6. Export ----
df = pd.DataFrame(rows)
if df.empty:
    print("No proteins passed the filters.")
else:
    df = df.drop_duplicates().sort_values(["Pfam_ID", "E_value"])
    out_csv = WORK / "Cucumis_melo_CesA_CSL_candidates.csv"
    df.to_csv(out_csv, index=False)
    per = df.groupby("Protein_ID")["Pfam_ID"].nunique()
    both = sorted(per[per == len(PFAMS)].index)
    both_csv = WORK / "Cucumis_melo_both_domains.csv"
    pd.Series(both, name="Protein_ID").to_csv(both_csv, index=False)
    print(df.to_string(index=False))
    print(f"\nUnique candidate proteins: {df['Protein_ID'].nunique()}")
    print(f"Proteins with BOTH domains: {len(both)}")
    print("Results saved in:", WORK)
    try:
        os.startfile(WORK)   # opens the results folder
    except Exception:
        pass

print("\nAnalysis completed.")

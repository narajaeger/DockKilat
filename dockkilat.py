import pandas as pd
import subprocess
import os
import shutil
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import AllChem
from Bio.PDB import PDBList

# --- KONFIGURASI APLIKASI ---
# Path Vina diatur ke path absolut (HARUS SAMA DENGAN LOKASI VINA.EXE ANDA)
VINA_PATH = r"C:\DockKilat_app\vina.exe" 
# OpenBabel diinstal di Conda environment, jadi cukup panggil 'obabel'
OBABEL_PATH = 'obabel' 

# --- FUNGSI DRUGLIKENESS ---
def hitung_druglikeness(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return None, "Error: SMILES tidak valid"
    mw = Descriptors.MolWt(mol) 
    logp = Descriptors.MolLogP(mol)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    pelanggaran_ro5 = 0
    if mw > 500: pelanggaran_ro5 += 1
    if logp > 5: pelanggaran_ro5 += 1
    if hbd > 5: pelanggaran_ro5 += 1
    if hba > 10: pelanggaran_ro5 += 1
    if pelanggaran_ro5 <= 1: status_kelayakan = "Layak (Lolos Ro5)"
    elif pelanggaran_ro5 <= 3: status_kelayakan = "Potensial (Perlu Studi Lanjut)"
    else: status_kelayakan = "Tidak Layak (Banyak Pelanggaran Ro5)"
    hasil = {"MW (g/mol)": round(mw, 2), "LogP": round(logp, 2), "HBD": hbd, "HBA": hba, "Pelanggaran Ro5": pelanggaran_ro5, "Status Kelayakan": status_kelayakan}
    return hasil, None

# --- FUNGSI PREDIKSI ADMET SEDERHANA ---
def prediksi_admet(mol):
    """Prediksi sederhana Bioavailabilitas dan Toksisitas berdasarkan aturan deskriptor."""
    
    logp = Descriptors.MolLogP(mol)
    mw = Descriptors.MolWt(mol)
    tpsa = Descriptors.TPSA(mol) 
    
    if logp < 5 and tpsa < 90:
        prediksi_bbb = "LULUS (Potensi Penetrasi Tinggi)"
    else:
        prediksi_bbb = "GAGAL (Potensi Penetrasi Rendah/Nol)"
        
    if mw > 400 and logp > 4:
        prediksi_tox = "RISIKO (Tinggi: Lipofilisitas dan MW tinggi)"
    else:
        prediksi_tox = "RISIKO RENDAH"
    
    return {
        "BBB Penetration": prediksi_bbb,
        "Mutagenicity Risk": prediksi_tox,
        "TPSA": round(tpsa, 2)
    }

# --- FUNGSI PREPARASI PROTEIN (MENGGUNAKAN OBABEL) ---
def download_dan_preparasi_protein(pdb_id, output_dir):
    cwd = os.getcwd() 
    try:
        print(f"\n[PROSES] Mengunduh Protein ID: {pdb_id}...")
        pdbl = PDBList()
        local_file = pdbl.retrieve_pdb_file(pdb_id, pdir=output_dir, file_format='pdb')
        
        receptor_pdb = os.path.join(output_dir, 'receptor.pdb')
        receptor_pdbqt = os.path.join(output_dir, 'receptor.pdbqt')
        
        if local_file and os.path.exists(local_file):
            if local_file != receptor_pdb:
                os.rename(local_file, receptor_pdb)
        else:
            raise FileNotFoundError(f"Gagal menemukan file yang diunduh untuk ID: {pdb_id}")
        
        # Bersihkan header PDB dan hanya simpan ATOM/HETATM/END
        with open(receptor_pdb, 'r') as infile:
            cleaned_lines = [line for line in infile if line.startswith('ATOM') or line.startswith('HETATM') or line.startswith('END')]
        with open(receptor_pdb, 'w') as outfile:
            outfile.writelines(cleaned_lines)

        print(f"\n[PROSES] Mengkonversi Receptor: {receptor_pdb} ke PDBQT (via OpenBabel)...")
        
        subprocess.run([
            OBABEL_PATH, 
            '-i', 'pdb', receptor_pdb, 
            '-o', 'pdbqt', 
            '-O', receptor_pdbqt,
            '-p' 
        ], check=True, capture_output=True, text=True) 

        # --- LANGKAH PEMBERSIHAN TAG FINAL (TORSDOF, ROOT/BRANCH) ---
        print(f"[PROSES] Membersihkan tag TORSDOF, ROOT/BRANCH dari receptor.pdbqt...")
        cleaned_pdbqt_lines = []
        tags_to_remove = ('ROOT', 'BRANCH', 'END_ROOT', 'TORSDOF')

        with open(receptor_pdbqt, 'r') as f:
            for line in f:
                is_tag_to_remove = any(line.startswith(tag) for tag in tags_to_remove)
                if not is_tag_to_remove:
                    cleaned_pdbqt_lines.append(line)

        with open(receptor_pdbqt, 'w') as f:
            f.writelines(cleaned_pdbqt_lines)
        # --- AKHIR LANGKAH PEMBERSIHAN ---
        
        print("[SUKSES] Preparasi Receptor Selesai.")
        return receptor_pdbqt
    
    except subprocess.CalledProcessError as e:
        print(f"[ERROR OBABEL] Gagal menjalankan OpenBabel. Pastikan OpenBabel terinstal.")
        print(f"Detail Error: {e.stderr}")
        return None
    except Exception as e:
        print(f"[ERROR UMUM] Gagal memproses protein. Detail: {e}")
        return None

# --- FUNGSI PREPARASI LIGAN (MENGGUNAKAN OBABEL) ---
def buat_ligan_pdbqt(smiles, output_dir):
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None: return None
            
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        
        ligand_mol = os.path.join(output_dir, 'ligand.mol')
        Chem.MolToMolFile(mol, ligand_mol)

        ligand_pdbqt = os.path.join(output_dir, 'ligand.pdbqt')

        print(f"[PROSES] Mengkonversi Ligan dari MOL ke PDBQT (via OpenBabel)...")
        
        subprocess.run([
            OBABEL_PATH, 
            '-i', 'mol', ligand_mol, 
            '-o', 'pdbqt', 
            '-O', ligand_pdbqt,
            '--partialcharge', 'gasteiger', 
            '--fillrc' 
        ], check=True, capture_output=True, text=True)
        
        print("[SUKSES] Preparasi Ligan Selesai.")
        return ligand_pdbqt
    except subprocess.CalledProcessError as e:
        print(f"[ERROR OBABEL] Gagal menjalankan OpenBabel saat konversi ligan. Detail: {e.stderr}")
        return None
    except Exception as e:
        print(f"[ERROR] Gagal membuat PDBQT ligan: {e}")
        return None

# --- FUNGSI INTERPRETASI BARU ---
def interpretasi_hasil(hasil_dl, skor_afinitas):
    """Menghasilkan interpretasi kualitatif berdasarkan Ro5, ADMET Dasar, dan Skor Vina."""
    
    try:
        skor = float(skor_afinitas)
    except (ValueError, TypeError):
        return "Interpretasi gagal: Skor afinitas tidak valid."
        
    pelanggaran_ro5 = hasil_dl["Pelanggaran Ro5"]
    prediksi_bbb = hasil_dl.get("BBB Penetration", "TIDAK DIHITUNG") 
    
    # 1. Interpretasi Farmakokinetik (Ro5 + BBB)
    interp_ro5 = f"Kelayakan Obat (Ro5): {'Sangat Baik' if pelanggaran_ro5 == 0 else 'Buruk'} ({pelanggaran_ro5} pelanggaran)."
    
    if "LULUS" in prediksi_bbb:
        interp_bbb = f"Penetrasi BBB: LULUS. Potensi distribusi ke otak ada."
    elif "GAGAL" in prediksi_bbb:
        interp_bbb = f"Penetrasi BBB: GAGAL. Disarankan untuk target non-SSP (Non-CNS)."
    else:
        interp_bbb = f"Penetrasi BBB: {prediksi_bbb}"

    # 2. Interpretasi Docking
    if skor <= -7.0:
        interp_dock = "Kekuatan Ikatan (Vina): Sangat Kuat. Afinitas ini mengindikasikan interaksi stabil dengan protein target."
    elif skor <= -5.0:
        interp_dock = "Kekuatan Ikatan (Vina): Sedang. Ikatan cukup layak, disarankan pengujian In Vitro."
    elif skor <= -1.0:
        interp_dock = "Kekuatan Ikatan (Vina): Lemah. Aktivitas biologis diragukan pada target ini."
    else:
        interp_dock = "Kekuatan Ikatan (Vina): Sangat Lemah/Nol. Senyawa tidak efektif pada situs ini."

    # 3. Kesimpulan Akhir
    is_good_candidate = skor <= -7.0 and pelanggaran_ro5 <= 1
    is_potential_candidate = skor <= -5.0 and pelanggaran_ro5 <= 1
    
    if is_good_candidate:
        kesimpulan = "\nKESIMPULAN: KANDIDAT UTAMA (Lead Compound) – Lolos filter Ro5 dan menunjukkan aktivitas docking yang sangat kuat. Lanjutkan ke studi In Vitro dan In Vivo."
    elif is_potential_candidate:
        kesimpulan = "\nKESIMPULAN: KANDIDAT POTENSIAL – Sifat fisikokimia baik dengan aktivitas sedang. Perlu optimasi struktur untuk meningkatkan skor Vina."
    else:
        kesimpulan = "\nKESIMPULAN: Tidak direkomendasikan. Struktur perlu dirancang ulang atau target harus diganti."
        
    return f"{interp_ro5}\n{interp_bbb}\n{interp_dock}{kesimpulan}"


# --- FUNGSI DOCKING (VINA) ---
def jalankan_docking(receptor_pdbqt, ligand_pdbqt, output_dir, center, box_size):
    config_path = os.path.join(output_dir, 'conf.txt')
    with open(config_path, 'w') as f:
        f.write(f"receptor = {os.path.basename(receptor_pdbqt)}\n")
        f.write(f"ligand = {os.path.basename(ligand_pdbqt)}\n")
        f.write(f"center_x = {center[0]}\n")
        f.write(f"center_y = {center[1]}\n")
        f.write(f"center_z = {center[2]}\n")
        f.write(f"size_x = {box_size[0]}\n")
        f.write(f"size_y = {box_size[1]}\n")
        f.write(f"size_z = {box_size[2]}\n")
        f.write("exhaustiveness = 8\n") 
        f.write("num_modes = 9\n") 
        f.write(f"out = docking_out.pdbqt\n") 

    print("\n[PROSES] Memulai Molecular Docking (Vina)...")
    
    cwd = os.getcwd()
    try:
        os.chdir(output_dir) 
        result = subprocess.run([VINA_PATH, '--config', 'conf.txt'], check=True, capture_output=True, text=True)
        vina_output = result.stdout
        
        print("[SUKSES] Molecular Docking Selesai.")
        return vina_output
        
    except subprocess.CalledProcessError as e:
        print(f"\n[ERROR FATAL] Gagal menjalankan Vina. Cek input dan VINA_PATH.")
        print(f"Output Vina: {e.stderr}")
        return None
    except FileNotFoundError:
        print(f"\n[ERROR FATAL] 'vina.exe' tidak ditemukan. Pastikan path absolut di VINA_PATH benar: {VINA_PATH}")
        return None
    finally:
        os.chdir(cwd) 


# --- FUNGSI UTAMA (UNTUK DIPANGGIL OLEH WEB SERVER) ---
def run_docking_pipeline(smiles, pdb_id, center_x, center_y, center_z):
    # Setup Data
    output_folder = "DockKilat_Results" # Ganti nama folder hasil
    box_size = (25, 25, 25) 
    center = (center_x, center_y, center_z)

    # Hapus folder hasil lama
    if os.path.exists(output_folder):
        shutil.rmtree(output_folder)
    os.makedirs(output_folder, exist_ok=True)
    
    # --- DEKLARASI VARIABEL UNTUK MENCEGAH NAMERROR ---
    receptor_pdbqt = None
    ligand_pdbqt = None
    vina_output = None
    # -----------------------------------------------------------

    # 2. PREDIKSI DRUG-LIKENESS & ADMET
    hasil_dl, error_dl = hitung_druglikeness(smiles)
    if error_dl: return {"status": "ERROR", "message": error_dl}
    
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return {"status": "ERROR", "message": "SMILES input tidak valid"}
    hasil_admet = prediksi_admet(mol)
    hasil_dl.update(hasil_admet)
    
    # 3. PREPARASI & DOCKING
    receptor_pdbqt = download_dan_preparasi_protein(pdb_id, output_folder)
    if not receptor_pdbqt: return {"status": "ERROR", "message": "Gagal preparasi protein. Cek log terminal."}
    
    ligand_pdbqt = buat_ligan_pdbqt(smiles, output_folder)
    if not ligand_pdbqt: return {"status": "ERROR", "message": "Gagal preparasi ligan. Cek log terminal."}
    
    # Menjalankan docking dan menangkap output Vina
    vina_output = jalankan_docking(receptor_pdbqt, ligand_pdbqt, output_folder, center, box_size)

    # 4. TAMPILKAN HASIL AKHIR DOCKING
    if vina_output:
        skor_afinitas_str = None
        for line in vina_output.splitlines():
            line_strip = line.strip()
            if line_strip.startswith('1') and not line_strip.startswith('1.') and 'Mode' not in line_strip: 
                parts = line_strip.split()
                if len(parts) >= 2:
                    skor_afinitas_str = parts[1]
                    break
        
        if skor_afinitas_str:
            interpretasi = interpretasi_hasil(hasil_dl, skor_afinitas_str)
            return {
                "status": "SUCCESS",
                "skor": skor_afinitas_str,
                "interpretasi": interpretasi,
                "drug_data": hasil_dl,
                "pdbqt_path": os.path.join(output_folder, 'docking_out.pdbqt')
            }
        else:
            return {"status": "ERROR", "message": "Docking selesai, tetapi skor afinitas tidak ditemukan. Cek output Vina di terminal."}
    
    return {"status": "ERROR", "message": "Vina gagal dijalankan. Cek VINA_PATH dan error di terminal."}

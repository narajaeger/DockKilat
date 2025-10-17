from flask import Flask, render_template, request, send_from_directory
import os
import shutil
import sys 

# --- SOLUSI FINAL UNTUK MODULE NOT FOUND ---
# Import file dockkilat.py (huruf kecil) yang ada di direktori yang sama
import dockkilat 
run_docking_pipeline = dockkilat.run_docking_pipeline
# --- END SOLUSI ---

app = Flask(__name__)

# Konfigurasi folder output
OUTPUT_FOLDER_NAME = 'DockKilat_Results'
APP_ROOT = os.path.dirname(os.path.abspath(__file__))
OUTPUT_FOLDER = os.path.join(APP_ROOT, OUTPUT_FOLDER_NAME)


@app.route('/', methods=['GET', 'POST'])
def index():
    results = None
    
    # --- DEKLARASI NILAI DEFAULT UNTUK FORM ---
    form_data = {
        'smiles_input': 'CC(=O)Oc1ccccc1C(=O)O',
        'pdb_id_input': '5K4P',
        'center_x': 45.0,
        'center_y': 25.0,
        'center_z': 15.0
    }
    # --- END DEKLARASI ---

    if request.method == 'POST':
        try:
            # 1. Ambil Input dari Form HTML
            smiles = request.form['smiles_input'].strip()
            pdb_id = request.form['pdb_id_input'].strip()
            center_x = float(request.form['center_x'])
            center_y = float(request.form['center_y'])
            center_z = float(request.form['center_z'])
            
            # --- UPDATE FORM DATA DENGAN INPUT BARU ---
            form_data.update(request.form)
            form_data['center_x'] = center_x
            form_data['center_y'] = center_y
            form_data['center_z'] = center_z
            # --- END UPDATE ---

            # 2. Jalankan Pipeline DockKilat
            results = run_docking_pipeline(smiles, pdb_id, center_x, center_y, center_z)
            
        except ValueError:
             results = {"status": "ERROR", "message": "Input koordinat harus berupa angka desimal."}
        except Exception as e:
            results = {"status": "ERROR", "message": f"Pipeline Error: {e}"}
            
    # Kembalikan hasil DAN data form terakhir ke template HTML
    return render_template('index.html', results=results, form_data=form_data)


# Route untuk mengunduh file PDBQT
@app.route('/download/<filename>')
def download_file(filename):
    # Mengirim file hasil docking dari folder DockKilat_Results ke pengguna
    return send_from_directory(OUTPUT_FOLDER, filename, as_attachment=True)


if __name__ == '__main__':
    # Pastikan folder templates ada
    if not os.path.exists(os.path.join(APP_ROOT, 'templates')):
        os.makedirs(os.path.join(APP_ROOT, 'templates'))
        
    print(f"--- SERVER DOCKKILAT DIMULAI ---")
    app.run(debug=True)


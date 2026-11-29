"""ChiralSpectra: interactive [6]helicene spectroscopy explorer.
Interactive visualization of electronic transitions and chiroptical spectra.
Run from the 07_ChiralSpectra folder of the project, or pass --root PATH.
"""
import argparse
import csv
import re
from pathlib import Path
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.image import imread

HC = 1239.841984
COLORS = ('#0891B2', '#C026D3')
MODES = ('Absorption', 'ECD', 'Fluorescence', 'CPL', 'Dissymmetry')
SOURCE = 'Abbate et al. (2014), Table 1, DOI: 10.1021/jp4105695'


def parse_orca(path):
    text = path.read_text(encoding='utf-8', errors='replace')
    if 'ORCA TERMINATED NORMALLY' not in text:
        raise ValueError(f'Incomplete ORCA calculation: {path.name}')
    def read_table(heading):
        section = text.split(heading, 1)[1]
        rows = []
        for line in section.splitlines():
            match = re.match(r'\s*0-1A\s*->\s*(\d+)-1A\s+(.+)', line)
            if match:
                fields = match.group(2).split()
                rows.append([int(match.group(1)), float(fields[0]), float(fields[2]), float(fields[3])])
            elif rows:
                break
        return np.array(rows, dtype=float)
    a = read_table('ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS')
    r = read_table('CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS')
    if a.shape != (20, 4) or r.shape != (20, 4) or not np.array_equal(a[:, :3], r[:, :3]):
        raise ValueError(f'Expected 20 matching electric-dipole transitions: {path.name}')
    return np.column_stack((a, r[:, 3]))  # state, eV, nm, f, R


def load_data(root):
    td = root / '04_Absorption_ECD'
    em = root / '05_Fluorescence_CPL'
    original = [parse_orca(td / f'Helicene_{x}_TDDFT.out') for x in 'AB']
    with (em / 'Literature_Emission_Data.csv').open(newline='', encoding='utf-8-sig') as f:
        entries = {r['enantiomer']: r for r in csv.DictReader(f)}
    emission = [entries[x] for x in 'PM']
    # Same explicitly provisional unit convention as Dissymmetry_Analysis.py.
    g = []
    for row in emission:
        mu = float(row['electric_dipole_au'])
        m = float(row['magnetic_dipole_au']) / (2 * 137.035999)
        g.append(4 * mu * m * np.cos(np.deg2rad(float(row['angle_deg']))) / (mu**2 + m**2))
    return original, emission, np.array(g)


def gaussian(wavelength, centers, weights, fwhm):
    energy = HC / wavelength
    sigma = fwhm / 2.354820045
    return np.exp(-0.5 * ((energy[:, None] - np.asarray(centers)[None, :]) / sigma)**2) @ np.asarray(weights)


def xyz(path):
    lines = path.read_text().splitlines()
    count = int(lines[0]); data = [s.split() for s in lines[2:2+count]]
    if count != 42 or len(data) != count:
        raise ValueError(f'Expected a 42-atom XYZ structure: {path.name}')
    return np.array([r[0] for r in data]), np.array([[float(v) for v in r[1:4]] for r in data])


class App:
    def __init__(self, window, root, data):
        self.window, self.root = window, root
        self.original, self.emission, self.g = data
        self.window.title('ChiralSpectra | [6]Helicene spectroscopy explorer')
        self.window.geometry('1200x820'); self.window.minsize(850, 650)
        style = ttk.Style(); style.theme_use('clam')
        style.configure('TButton', padding=7); style.configure('TNotebook.Tab', padding=(16, 8))
        banner = tk.Frame(window, bg='#173747', padx=20, pady=13); banner.pack(fill='x')
        tk.Label(banner, text='ChiralSpectra', font=('Segoe UI', 24, 'bold'), fg='white', bg='#173747').pack(anchor='w')
        tk.Label(banner, text='Quantum molecular chirality  |  [6]helicene  |  Spectroscopy explorer', fg='#d1e9ef', bg='#173747', font=('Segoe UI', 11)).pack(anchor='w')
        notebook = ttk.Notebook(window); notebook.pack(fill='both', expand=True, padx=12, pady=10)
        self.spec = ttk.Frame(notebook); self.struct = ttk.Frame(notebook); self.table = ttk.Frame(notebook); self.about = ttk.Frame(notebook)
        for tab, label in [(self.spec, 'Spectroscopy'), (self.struct, 'Molecules & orbitals'), (self.table, 'Transition data'), (self.about, 'Methods & sources')]:
            notebook.add(tab, text=label)
        self.make_spectroscopy(); self.make_structures(); self.make_table(); self.make_about()

    def make_spectroscopy(self):
        controls = ttk.Frame(self.spec, padding=10); controls.pack(fill='x')
        self.mode = tk.StringVar(value=MODES[0]); self.which = tk.StringVar(value='Both')
        self.fwhm = tk.DoubleVar(value=.20); self.sticks = tk.BooleanVar(value=False)
        ttk.Label(controls, text='Spectrum').grid(row=0, column=0, sticky='w')
        combo = ttk.Combobox(controls, textvariable=self.mode, values=MODES, state='readonly', width=17)
        combo.grid(row=1, column=0, padx=(0, 18)); combo.bind('<<ComboboxSelected>>', self.draw)
        ttk.Label(controls, text='Enantiomers').grid(row=0, column=1, sticky='w')
        select = ttk.Combobox(controls, textvariable=self.which, values=('Both','First','Second'), state='readonly', width=10)
        select.grid(row=1, column=1, padx=(0, 18)); select.bind('<<ComboboxSelected>>', self.draw)
        self.width_label = ttk.Label(controls, text='Gaussian FWHM: 0.20 eV'); self.width_label.grid(row=0, column=2, sticky='w')
        self.scale = ttk.Scale(controls, from_=.05, to=.50, variable=self.fwhm, command=self.draw, length=220); self.scale.grid(row=1, column=2, sticky='w')
        ttk.Checkbutton(controls, text='Transition sticks', variable=self.sticks, command=self.draw).grid(row=1,column=3,padx=12)
        ttk.Button(controls, text='Save plot', command=self.save_plot).grid(row=1,column=4,padx=5)
        ttk.Button(controls, text='Export CSV', command=self.save_csv).grid(row=1,column=5,padx=5)
        self.info = ttk.Label(self.spec, padding=(12, 6), wraplength=1050, justify='left'); self.info.pack(fill='x')
        self.fig = Figure(figsize=(9,5), dpi=100, layout='constrained'); self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.spec); self.canvas.get_tk_widget().pack(fill='both', expand=True)
        NavigationToolbar2Tk(self.canvas, self.spec).update(); self.draw()

    def draw(self, *_):
        if not hasattr(self,'ax'): return
        mode = self.mode.get(); width = self.fwhm.get(); self.width_label.configure(text=f'Gaussian FWHM: {width:.2f} eV')
        self.scale.configure(state='disabled' if mode=='Dissymmetry' else 'normal')
        ax = self.ax; ax.clear(); self.export_rows = []
        original = mode in ('Absorption','ECD'); names = ['Helicene A','Helicene B'] if original else ['P-helicene','M-helicene']
        selected = [0,1] if self.which.get()=='Both' else [0] if self.which.get()=='First' else [1]
        if mode == 'Dissymmetry':
            ax.bar([names[i] for i in selected], self.g[selected], color=[COLORS[i] for i in selected], width=.45)
            ax.set_ylabel('Estimated g_lum (dimensionless)'); self.export_header = ['enantiomer','estimated_g_lum']
            self.export_rows = [[names[i], self.g[i]] for i in selected]
            ax.set_ylim(-max(abs(self.g))*1.25, max(abs(self.g))*1.25)
            note = 'Estimated luminescence dissymmetry (Bohr-magneton convention) | Equal magnitude, opposite sign.'
            self.source_note = f'{SOURCE}; P: reported dipoles; M: parity-derived. Estimate assumes magnetic moment in Bohr magnetons; rounded inputs and unit convention limit accuracy.'
        else:
            w = np.linspace(190,390,1500) if original else np.linspace(300,520,1500)
            self.export_header = ['wavelength_nm']+[names[i] for i in selected]; curves=[]
            for i in selected:
                if original:
                    t = self.original[i]; centers = t[:,1]; weights = t[:,3 if mode=='Absorption' else 4]
                else:
                    row = self.emission[i]; centers = [HC/float(row['wavelength_nm'])]; weights = [float(row['dipole_strength_reported' if mode=='Fluorescence' else 'rotatory_strength_length_reported'])]
                y = gaussian(w, centers, weights, width); curves.append(y)
                ax.plot(w, y, color=COLORS[i], ls='-' if i==0 else '--', lw=2.1, label=names[i])
                if self.sticks.get(): ax.vlines(HC/np.asarray(centers), 0, weights, color=COLORS[i], alpha=.35)
            self.export_rows = np.column_stack([w]+curves).tolist()
            ax.set_xlabel('Wavelength (nm)'); ax.set_ylabel({'Absorption':'Broadened oscillator strength (relative)', 'ECD':'Broadened rotatory strength (relative)', 'Fluorescence':'Relative emission intensity (reported D scale)', 'CPL':'Relative CPL intensity (reported R scale)'}[mode]); ax.legend(loc='best')
            if original:
                a,b=self.original
                note = 'CAM-B3LYP/def2-TZVP | 20 singlet transitions per enantiomer. ' + (f'Maximum Δf: {np.max(abs(a[:,3]-b[:,3])):.5g}.' if mode=='Absorption' else f'Opposite R signs: {np.sum(a[:,4]*b[:,4]<0)}/20.')
                self.source_note = 'ORCA 6.1.1 full TD-DFT; A/B absolute handedness remains unassigned.'
            else:
                note = 'Electronic emission band | S₁ → S₀ | 372 nm [1] | ' + ('Equivalent emission intensities.' if mode=='Fluorescence' else 'Opposite circular polarization.')
                self.source_note = f'{SOURCE}; P: reported transition; M: parity-derived. Gaussian-broadened electronic band.'
        ax.axhline(0,color='#657780',lw=.8); ax.grid(alpha=.18); ax.set_title(f'[6]Helicene | {mode}', color='#173747', fontsize=15)
        self.info.configure(text=note); self.canvas.draw_idle()

    def save_plot(self):
        path=filedialog.asksaveasfilename(defaultextension='.png', initialfile=self.mode.get()+'_ChiralSpectra.png', filetypes=[('PNG image','*.png'),('PDF document','*.pdf')])
        if path:
            # Include provenance in the exported figure itself.
            note = self.source_note
            import textwrap
            footer = self.fig.text(.5,.005,'\n'.join(textwrap.wrap(note, 115)), ha='center',va='bottom',fontsize=7)
            engine = self.fig.get_layout_engine(); engine.set(rect=(0,.08,1,.92))
            try: self.fig.savefig(path,dpi=220)
            finally: footer.remove(); engine.set(rect=(0,0,1,1)); self.canvas.draw_idle()

    def save_csv(self):
        path=filedialog.asksaveasfilename(defaultextension='.csv', initialfile=self.mode.get()+'_ChiralSpectra.csv', filetypes=[('CSV file','*.csv')])
        if path:
            with open(path,'w',newline='',encoding='utf-8') as f:
                writer=csv.writer(f); writer.writerow(self.export_header); writer.writerows(self.export_rows)
            Path(path+'.source.txt').write_text(self.source_note+('' if self.mode.get()=='Dissymmetry' else f'\nFWHM: {self.fwhm.get():.3f} eV')+'\n',encoding='utf-8')

    def make_structures(self):
        controls=ttk.Frame(self.struct,padding=10); controls.pack(fill='x')
        self.view = tk.StringVar(value='Optimized geometry'); self.molecule=tk.StringVar(value='A')
        for var,values in [(self.molecule,('A','B')),(self.view,('Optimized geometry','HOMO','LUMO'))]:
            cb=ttk.Combobox(controls,textvariable=var,values=values,state='readonly',width=21);cb.pack(side='left',padx=5); cb.bind('<<ComboboxSelected>>',self.draw_structure)
        ttk.Label(controls,text='Drag the 3D geometry to rotate.').pack(side='left',padx=12)
        self.sf=Figure(figsize=(8,5),dpi=100,layout='constrained'); self.sc=FigureCanvasTkAgg(self.sf,master=self.struct); self.sc.get_tk_widget().pack(fill='both',expand=True)
        self.draw_structure()

    def draw_structure(self,*_):
        if not hasattr(self,'sf'): return
        self.sf.clear(); letter=self.molecule.get(); mode=self.view.get()
        try:
            if mode=='Optimized geometry':
                ax=self.sf.add_subplot(111,projection='3d'); symbols, p=xyz(self.root/'02_Ground_State_DFT'/f'Helicene_{letter}_OPT.xyz')
                for i in range(len(p)):
                    for j in range(i):
                        cutoff=1.7 if symbols[i]==symbols[j]=='C' else 1.25
                        if np.linalg.norm(p[i]-p[j])<cutoff:
                            ax.plot(*p[[i,j]].T,c='#85969c',lw=2)
                for element,color,size in [('C',COLORS['AB'.index(letter)],65),('H','#cdd5d8',24)]:
                    ax.scatter(*p[symbols==element].T,c=color,s=size,depthshade=True,edgecolors='#536773',linewidths=.4,label=element)
                ax.set_box_aspect(np.ptp(p,axis=0)); ax.set_axis_off(); ax.legend(); ax.set_title(f'Helicene {letter} | r2SCAN-3c optimized ground-state geometry')
            else:
                ax=self.sf.add_subplot(111); ax.imshow(imread(self.root/'03_Frontier_Orbitals'/f'Helicene_{letter}_{mode}.png'));ax.axis('off');ax.set_title(f'Helicene {letter} | {mode} | Avogadro visualization')
        except (OSError, ValueError) as e:
            self.sf.clear(); ax=self.sf.add_subplot(111);ax.axis('off');ax.text(.5,.5,str(e),ha='center',wrap=True)
        self.sc.draw_idle()

    def make_table(self):
        a,b=self.original
        ttk.Label(self.table,text=f'Electronic transitions: {len(a)} transitions per enantiomer | max energy difference {np.max(abs(a[:,1]-b[:,1])):.8f} eV',padding=12).pack(anchor='w')
        columns=('state','A eV','B eV','A nm','B nm','A f','B f','A R','B R')
        tree=ttk.Treeview(self.table,columns=columns,show='headings',height=20)
        for col in columns: tree.heading(col,text=col);tree.column(col,width=92,anchor='center')
        for ar,br in zip(a,b): tree.insert('','end',values=(int(ar[0]),f'{ar[1]:.6f}',f'{br[1]:.6f}',f'{ar[2]:.1f}',f'{br[2]:.1f}',f'{ar[3]:.7f}',f'{br[3]:.7f}',f'{ar[4]:.5f}',f'{br[4]:.5f}'))
        tree.pack(fill='both',expand=True,padx=12,pady=8)
        ttk.Label(self.table,text='f = oscillator strength; R = electric-dipole rotatory strength (10⁻⁴⁰ cgs).',padding=10).pack(anchor='w')

    def make_about(self):
        msg = '''RESEARCH QUESTION
How does molecular handedness influence electronic structure and optical response?

MOLECULAR AND ELECTRONIC STRUCTURE
Avogadro and PyMOL: molecular construction, coordinate reflection and orbital visualization. ORCA 6.1.1: r2SCAN-3c ground-state DFT and full TD-DFT (CAM-B3LYP/def2-TZVP, 20 singlets per enantiomer).

SPECTRAL MODELLING
Gaussian broadening visualizes absorption, ECD, fluorescence and CPL. Emission uses the reported P-[6]helicene transition in Abbate et al. (2014), Table 1, with M values derived by parity symmetry. Dissymmetry estimates use rounded transition dipoles and an assumed magnetic-moment unit convention.

INTERPRETATION
Ordinary spectra coincide; chiroptical responses reverse sign. The models use electronic bands; vibronic effects require further analysis. A/B absolute handedness is unassigned. No converged independent S1 geometry or ground-state frequency calculation is included.

REFERENCES
[1] Abbate et al. (2014): 10.1021/jp4105695
Vibronic coupling (2016): 10.1021/acs.jctc.6b00109
Chemical Reviews (2025), Figure 15: 10.1021/acs.chemrev.5c00359

ChiralSpectra | Interactive molecular spectroscopy and data visualization.'''
        text=tk.Text(self.about,wrap='word',font=('Segoe UI',11),padx=20,pady=15,relief='flat');text.pack(fill='both',expand=True);text.insert('1.0',msg);text.configure(state='disabled')


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent.parent);parser.add_argument('--check',action='store_true');parser.add_argument('--smoke-test',action='store_true',help=argparse.SUPPRESS);args=parser.parse_args()
    try:
        data=load_data(args.root)
    except (OSError, ValueError, KeyError, IndexError) as e:
        raise SystemExit(f'Unable to load research data: {e}\nCheck --root and the research filenames.')
    a,b=data[0]; print(f'Loaded {len(a)} A transitions and {len(b)} B transitions.');print(f'Maximum excitation energy difference: {np.max(abs(a[:,1]-b[:,1])):.8f} eV');print(f'Opposite ECD signs: {np.sum(a[:,4]*b[:,4]<0)}/{len(a)}');print(f'Emission band: {data[1][0]["wavelength_nm"]} nm; provisional g_lum: {data[2]}')
    if args.check: return
    win=tk.Tk();app=App(win,args.root,data)
    if args.smoke_test:
        for mode in MODES: app.mode.set(mode);app.draw();win.update()
        for view in ('Optimized geometry','HOMO','LUMO'):
            app.view.set(view);app.draw_structure();win.update()
        win.after(100,win.destroy)
    win.mainloop()

if __name__=='__main__': main()

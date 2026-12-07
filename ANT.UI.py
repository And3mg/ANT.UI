#pyinstaller --windowed --icon="Icon.ico" --paths="." ANT.UI.py
import os
import re
import sys
import shutil
import traceback

# Data folders and USER_CONF.txt are read relative to the program folder, wherever it is launched from
os.chdir(os.path.dirname(sys.executable) if getattr(sys, 'frozen', False) else os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib.pyplot as plt
from os import listdir, mkdir
from tkinter import messagebox
from tkinter import *
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from customtkinter import CTkButton as Button
from customtkinter import CTkCanvas as Canvas
from customtkinter import CTkFrame as Frame
from customtkinter import CTkComboBox as Combobox
from customtkinter import CTkLabel as Label
from customtkinter import CTkSlider as Slider
from customtkinter import CTkCheckBox as Checkbutton
from customtkinter import CTkToplevel as Toplevel
from customtkinter import CTkOptionMenu as Menu
from customtkinter import CTkTextbox as Textbox
from customtkinter import CTkEntry as Text


import customtkinter
customtkinter.set_appearance_mode("System")  # Modes: system (default), light, dark
customtkinter.set_default_color_theme("blue")  # Themes: blue (default), dark-blue, green

__version__ = '1.1.1'

class Scale:

    def __init__(self, frame, name, from_n, to_n, resol):
       
        self.label = Label(frame,  text = f'{name} = 0', font = ('Arial', 12))
        # round, not int: (to - from)/resol can come out as 452.99999... and one step fewer would put the
        # slider positions off the resol grid
        self.slider = Slider(frame, from_= from_n , to= to_n, number_of_steps=max(1, round((to_n-from_n)/resol)),
                            width = 150, orientation='horizontal', command=self.update)
        self.slider_plus = Button(frame,  text = '+', width=5, command = self.Move_slider_plus)
        self.slider_minus = Button(frame,  text = '-', width=5, command = self.Move_slider_minus)

        self.label.pack(side = 'top', expand = True)
        self.slider_minus.pack(side = 'left')
        self.slider.pack(side = 'left', expand = True)
        self.slider_plus.pack(side = 'left')

        self.resol = resol
        self.name = name
        frac = f'{resol:g}'.partition('.')[2]
        self.decimals = len(frac)

    def Move_slider_plus(self):
        self.set(self.get() + self.resol)

    def Move_slider_minus(self):
        self.set(self.get() - self.resol)

    def get(self):
        return float(self.slider.get())
    def update(self, val):
        '''Label shows the value the slider holds (callers pass the already snapped value).'''
        txt = f'{float(val):.{self.decimals}f}'
        if float(txt) == 0:
            txt = f'{0:.{self.decimals}f}'      # no "-0.0"
        self.label.configure(text= f'{self.name} = {txt}')
    def set(self,x):
        self.slider.set(x)
        self.update(self.get())




#%% GLOBAl MEMORY
root = None
fig = None
ax = None
#%% DICTIONARY INDEX

from _DICS import *

#%% CODIGO PLOTEAR


def sphere(axes, poss, r, c):
    u, v = np.mgrid[0:2*np.pi:10j, 0:np.pi:6j]
    x = r*np.cos(u)*np.sin(v) +poss[0]
    y = r*np.sin(u)*np.sin(v) +poss[1]
    z = r*np.cos(v) +poss[2]
    #axes.plot_wireframe(x, y, z, color= c, linewidth = 2)
    axes.plot_surface(x, y, z, color= c, linewidth = 2)
    return

def set_axes_equal(ax):
    '''Make axes of 3D plot have equal scale so that spheres appear as spheres,
    cubes as cubes, etc..  This is one possible solution to Matplotlib's
    ax.set_aspect('equal') and ax.axis('equal') not working for 3D.

    Input
      ax: a matplotlib axis, e.g., as output from plt.gca().
    '''

    x_limits = ax.get_xlim3d()
    y_limits = ax.get_ylim3d()
    z_limits = ax.get_zlim3d()

    x_range = abs(x_limits[1] - x_limits[0])
    x_middle = np.mean(x_limits)
    y_range = abs(y_limits[1] - y_limits[0])
    y_middle = np.mean(y_limits)
    z_range = abs(z_limits[1] - z_limits[0])
    z_middle = np.mean(z_limits)

    # The plot bounding box is a sphere in the sense of the infinity
    # norm, hence I call half the max range the plot radius.
    plot_radius = 0.25*max([x_range, y_range, z_range])

    ax.set_xlim3d([x_middle - plot_radius, x_middle + plot_radius])
    ax.set_ylim3d([y_middle - plot_radius, y_middle + plot_radius])
    ax.set_zlim3d([z_middle - plot_radius, z_middle + plot_radius])
    ax.set_xlabel(r'X $[\AA]$')
    ax.set_ylabel(r'Y $[\AA]$')
    ax.set_zlabel(r'Z $[\AA]$')

    ax.set_facecolor(bg_color)

    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False  
    ax.xaxis.pane.set_edgecolor(bg_color)
    ax.yaxis.pane.set_edgecolor(bg_color)
    ax.zaxis.pane.set_edgecolor(bg_color)
    #ax.axis('off')
    ax.grid(False)
    return

#%% ATOM MANAGMENT

def List_from_dir(Dir, extensions = ''):
    archives = []
    # sorted: os.listdir order is arbitrary on Linux, and the first entry is the default selection
    for x in sorted(listdir(f'./{Dir}'), key = str.lower):
        temp = x.split('.')
        if len(temp) > 1:
            if extensions:
                if temp[-1] == extensions:
                    archives.append(temp[0])
            else:
                archives.append(x)
    return archives

def find_center(atoms):
    if len(atoms) == 0:       # molecule-free junction (PureMetalic)
        return np.zeros(3)
    if len(atoms) >= 0:
        position = []
        for atom in atoms:
            position.append(np.array(atom[-3:]))
        return np.mean(np.array(position), axis = 0)
    else: return None

class xyz_object():
    
    def __init__(self, route):
        self.name = route.split('/')[-1].split('.')[0]
        self.mol_flag = False
        self.U = {}
        if route.split('/')[0] == 'Molecules':
            self.mol_flag = True
        with open(route) as text: #Leemos la molecula
            self.N = int(text.readline())
            temp = text.readline()
            if self.mol_flag and not ('PureMetalic' in self.name):
                self.U = parse_u_line(temp)
            # blank lines (e.g. at the end of the file) are skipped; anything after the N atoms is ignored
            atom_lines = [line.split() for line in text if line.strip()]
        if len(atom_lines) < self.N:
            raise ValueError(f'{route}: the first line says {self.N} atoms but the file has {len(atom_lines)} atom lines.')
        self.poss = np.zeros((self.N, 3))
        self.elements = np.zeros((self.N), dtype = '<U2')
        for i, fields in enumerate(atom_lines[:self.N]):
            try:
                self.elements[i] = fields[0]
                self.poss[i] = [float(x) for x in fields[1:4]]
            except (ValueError, IndexError):
                raise ValueError(f'{route}: atom line {i+1} should be "element x y z", not "{" ".join(fields)}".')
        self.CM = find_center(self.poss)
        self.poss = self.poss-self.CM
        self.CM = find_center(self.poss)
        
        if self.mol_flag:
            self.Molecular_atoms = np.unique(self.elements)
            
        self.semi_infinite_layer = np.zeros(self.N, dtype = 'bool')    
        self.extremes = np.zeros(self.N, dtype = 'bool')                                                     
                                                 
        if not self.mol_flag:
            self.poss = self.poss-self.CM
            self.CM = find_center(self.poss)
            if self.name.split('_')[0] == 'Block':
                self.semi_infinite_layer = np.logical_xor(self.poss[:,2].min() == self.poss[:,2], True)
                self.extremes = np.logical_xor(self.poss[:,2].min() == self.poss[:,2], True)
            else:
                self.semi_infinite_layer = (self.poss[:,2].max() == self.poss[:,2]) + \
                    (np.unique(self.poss[:,2])[np.unique(self.poss[:,2]).argsort()][-2] == self.poss[:,2])
                self.extremes = (self.poss[:,2].max() == self.poss[:,2]) 


        self.spatial_coords = np.array([0.,0.,0.])
        self.euler_angles = np.array([0.,0.,0.])
        self.poss0 = self.poss.copy()   # unrotated geometry; self.poss = poss0 rotated by euler_angles
        self.find_neighbors()

    def chiral_mol(self):
        self.poss0 = self.poss0@np.diag([1,-1,1])
        self.true_coordinates()

    def reflection_z(self):
        self.poss0 = self.poss0@np.diag([1,1,-1])
        self.true_coordinates()

    def true_coordinates(self):
        '''Rotate the unrotated geometry by the current Euler angles (x, then y, then z) and translate it.'''
        phi = self.euler_angles[0]*2*np.pi/360
        theta = self.euler_angles[1]*2*np.pi/360
        chi = self.euler_angles[2]*2*np.pi/360

        rotationXi = np.array([[1,0,0],
                             [0, np.cos(phi), np.sin(phi)],
                             [0, -np.sin(phi), np.cos(phi)]])
        
        rotationYi = np.array([[np.cos(theta), 0 , np.sin(theta)],
                             [0,1,0],
                             [-np.sin(theta), 0, np.cos(theta)]])
    
        rotationZi = np.array([[np.cos(chi), np.sin(chi), 0],
                             [-np.sin(chi), np.cos(chi), 0],
                             [0, 0, 1]])
        
        self.poss = self.poss0@rotationXi@rotationYi@rotationZi

        return self.poss+self.spatial_coords

    def change_elem(self, nw_elem):
        rate = radius[nw_elem]/radius[self.elements[0]]

        for i in range(self.N):
            self.elements[i] = nw_elem

        self.poss0 = self.poss0*rate
        self.true_coordinates()
        
    def find_neighbors(self):
        self.neigh_count = np.zeros(self.N, dtype = 'int')
        for i,r0 in enumerate(self.poss):
            temp = np.linalg.norm(self.poss - r0, axis = 1)
            if not self.extremes[i]:
                self.neigh_count[i] = np.sum(temp<2*radius[f'{self.elements[i]}'])-1
            else:
                self.neigh_count[i] = 10        
        
    def plot_object(self, ax):
        
        temp = self.true_coordinates()
        '''
        for i in range(self.N):
            sphere(ax, temp[i],
                    radius[self.elements[i]], colores[self.elements[i]])
        '''
        if not self.mol_flag:
            for i in range(self.N):
                if self.neigh_count[i]<10:
                    sphere(ax, temp[i],
                           radius[self.elements[i]], colores[self.elements[i]])
        elif self.mol_flag:
            for i in range(self.N):
                sphere(ax, temp[i],
                       radius[self.elements[i]], colores[self.elements[i]])
        


def place_bottom_electrode(electrode):
    '''Turn a top-electrode template into the bottom electrode. FCC [111] templates are rotated
    (y 180, z 60) so the ABC stacking continues across the gap; other templates are mirrored in z.'''
    if '[111]' in electrode.name:
        electrode.euler_angles = np.array([0., 180., 60.])
    else:
        electrode.reflection_z()
    electrode.spatial_coords = np.array([0., 0., -11.])
    return electrode

def next_output_name(base, folder = 'Outputs'):
    '''base-NNNN with NNNN one above the highest existing number, so deleted folders never cause a clash.'''
    pattern = re.compile(re.escape(base) + r'-(\d+)$')
    numbers = [int(m.group(1)) for m in (pattern.match(x) for x in listdir(folder)) if m]
    return f'{base}-{max(numbers, default = 0)+1:04}'

def rotation_angles(frm, to, by):
    '''Angles of a rotation scan: from frm in equal steps of by degrees, never past to. to is the last angle when
    to - frm is a multiple of by; otherwise the scan stops at the last whole step before it (see rotation_note).'''
    if by == 0 or (to-frm)*by < 0:
        raise ValueError('Rotation Assistant: the step must be non-zero and go from "from" towards "to".')
    return frm + by*np.arange(int(np.floor((to-frm)/by + 1e-9))+1)

def rotation_note(to, angles):
    '''Empty when the scan ends at to; otherwise says where it ends.'''
    if abs(angles[-1] - to) < 1e-6:
        return ''
    return f'{to:g} deg is not a whole number of steps from the start: the last angle is {angles[-1]:g} deg.'

def optional_int(text, label):
    '''Empty or "auto" means automatic (None); anything else must be an integer.'''
    text = text.strip()
    if text.lower() in ['', 'auto']:
        return None
    try:
        return int(text)
    except ValueError:
        raise ValueError(f'{label} must be an integer or empty (automatic), not "{text}".')

def z_atom_indices(text, n_atoms):
    '''Molecule atoms (0-based, as listed in the dialog) to relax only along z.'''
    try:
        indices = [int(x) for x in text.replace(',', ' ').split()]
    except ValueError:
        raise ValueError(f'z-only atoms: write atom indices separated by spaces, not "{text.strip()}".')
    wrong = [i for i in indices if not 0 <= i < n_atoms]
    if wrong:
        raise ValueError(f'z-only atoms: {wrong} not in the molecule (indices 0 to {n_atoms-1}).')
    return sorted(set(indices))

def soc_unavailable(objs):
    '''Metals of the junction that have no SOC factors (SOC inputs cannot be written for them).'''
    return sorted({e for obj in objs for e in obj.elements if e in Electrode_elem and e not in SOC_PARAMS})

def open_in_system(path):
    if sys.platform.startswith('win'):
        os.startfile(path)
    else:
        import subprocess
        subprocess.Popen(['open' if sys.platform == 'darwin' else 'xdg-open', path])

#%% Output generation


from _DFT import *

SOC_FLAG = True
try:
    from _SOC import *
except:
    SOC_FLAG = False

from _OUT import *
from _SUMMARY import describe_export, summary_text


#%% TKINTER WINDOW 

class object_controls():
    global root, ax
    
    def __init__(self, xyz_object, frame):
        self.obj = xyz_object
                
        #Frame 1 for controling the electrode in cartesian axes
        self.frame_1 = Frame(frame)
        self.frame_1.configure(width=720,height=50)
        self.frame_1.pack(pady = 5, fill = 'both')
        
        self.frame_x = Frame(self.frame_1, width = 240)
        self.slider_x = Scale(self.frame_x, 'x', -20, 20, 0.1)
        self.frame_x.pack(side = 'left', expand = True)

        self.frame_y = Frame(self.frame_1, width = 240)
        self.slider_y = Scale(self.frame_y, 'y', -20, 20, 0.1)
        self.frame_y.pack(side = 'left', expand = True)

        self.frame_z = Frame(self.frame_1, width = 240)
        self.slider_z = Scale(self.frame_z, 'z', -20, UserInfo['ZMAX'], 0.1)
        self.frame_z.pack(side = 'left', expand = True)
        
        #Frame 2 for controling the electrode in euler angles
        self.frame_2 = Frame(frame)
        self.frame_2.configure(width=720,height=50)
        self.frame_2.pack(pady = 5, fill = 'both')
        
        self.frame_phi = Frame(self.frame_2, width = 240)
        self.slider_phi = Scale(self.frame_phi, 'phi', -180, 180, 1)
        self.frame_phi.pack(side = 'left', expand = True)

        self.frame_theta = Frame(self.frame_2, width = 240)
        self.slider_theta = Scale(self.frame_theta, 'theta', -180, 180, 1)
        self.frame_theta.pack(side = 'left', expand = True)

        self.frame_psi = Frame(self.frame_2, width = 240)
        self.slider_psi = Scale(self.frame_psi, 'psi', -180, 180, 1)
        self.frame_psi.pack(side = 'left', expand = True)
        
        if self.obj.mol_flag:
            self.frame_3 = Frame(frame)
            self.frame_3.configure(width=720,height=25)
            self.frame_3.pack(pady = 5, fill = 'both')
            
            self.chiral_btn = Button(self.frame_3,  text = 'Specular Reflection', command=self.chiral)
            self.chiral_btn.pack(expand = True)
            self.chiral_flag = False
            
    def chiral(self):
        if not self.chiral_flag:
            self.chiral_btn.configure(text_color = 'black')
            self.chiral_flag = not self.chiral_flag
        else:
            self.chiral_btn.configure(text_color = 'white')
            self.chiral_flag = not self.chiral_flag
        self.obj.chiral_mol()     

    
    def destroy(self):
        self.frame_1.destroy()
        self.frame_2.destroy()
        if self.obj.mol_flag: self.frame_3.destroy()
    
    def update(self):
        self.obj.spatial_coords = np.array([self.slider_x.get(),self.slider_y.get(),self.slider_z.get()])
        self.obj.euler_angles = np.array([self.slider_phi.get(),self.slider_theta.get(),self.slider_psi.get()])


class toplevel_opt():

    def __init__(self, opt_data, molecule, returner):
        self.window = Toplevel()
        self.window.geometry("500x360")
        self.window.title("Optimization options")
        
        #Frames for electrode data
        self.frame_1 = Frame(self.window)
        self.frame_1.configure(width=500,height=50)
        self.frame_1.pack(pady = 0, fill = 'both')

        self.frame_2 = Frame(self.window)
        self.frame_2.configure(width=500,height=50)
        self.frame_2.pack(pady = 10, fill = 'both')

        self.frame_3 = Frame(self.window)
        self.frame_3.configure(width=500,height=50)
        self.frame_3.pack(pady = 0, fill = 'both')

        self.frame_4 = Frame(self.window)
        self.frame_4.configure(width=500,height=50)
        self.frame_4.pack(pady = 10, fill = 'both')


        #Top electrode
        self.label_top = Label(self.frame_1,  text = 'Top electrode: Bethe Layer', font = ('Arial', 18))
        self.menu_bethe_top = Menu(self.frame_2, values=['fix','z'])
        self.label_top1 = Label(self.frame_3,  text = 'Top electrode', font = ('Arial', 18))
        self.menu_top = Menu(self.frame_4, values=['fix','all','z'])

        self.label_top.pack(side= 'left', expand=True)
        self.menu_bethe_top.pack(side = 'left', expand  =True)
        self.label_top1.pack(side='left', expand = True)
        self.menu_top.pack(side='left', expand = True)
        
        #Bottom electrode


        self.label_bottom = Label(self.frame_1,  text = 'Bottom tip: Bethe Layer', font = ('Arial', 18))
        self.menu_bethe_bottom = Menu(self.frame_2, values=['fix','z'])
        self.label_bottom1 = Label(self.frame_3,  text = 'Bottom electrode', font = ('Arial', 18))
        self.menu_bottom = Menu(self.frame_4, values=['fix','all','z'])

        self.label_bottom.pack(side= 'right', expand=True)
        self.menu_bethe_bottom.pack(side = 'right', expand  =True)
        self.label_bottom1.pack(side= 'right', expand=True)
        self.menu_bottom.pack(side='right', expand = True)

        #Frame for molecule
        self.frame_mol = Frame(self.window)
        self.frame_mol.configure(width=500,height=100)
        self.frame_mol.pack(pady = 25, fill = 'both')

        self.label_mol = Label(self.frame_mol,  text = 'Molecule: ', font = ('Arial', 18))
        self.menu_mol = Menu(self.frame_mol, values=['fix','all','z','all, some only z'], command= self.mol_choose_if)

        self.label_mol.pack(side = 'left', expand = True)
        self.menu_mol.pack(side = 'right', expand = True)

        #Frame for chains
        self.frame_chains = Frame(self.window)
        self.frame_chains.configure(width=500,height=100)
        self.frame_chains.pack(pady = 10, fill = 'both')

        self.label_chains = Label(self.frame_chains,  text = 'Chains: ', font = ('Arial', 18))
        self.menu_chains = Menu(self.frame_chains, 
                                values=['none', 'first step', 'every step'])

        self.label_chains.pack(side = 'left', expand = True)
        self.menu_chains.pack(side = 'right', expand = True)
        
        #Frame for Nopt
        self.frame_Nopt = Frame(self.window)
        self.frame_Nopt.configure(width=500,height=100)
        self.frame_Nopt.pack(pady = 10, fill = 'both')

        self.label_Nopt = Label(self.frame_Nopt,  text = 'Number of optimization steps: ', font = ('Arial', 14))
        self.text_Nopt = Text(self.frame_Nopt, width = 60, height = 2, font=('consolas', 14))

        self.label_Nopt.pack(side = 'left', expand=True)
        self.text_Nopt.pack(side = 'left', expand=True)


        self.opt_in_ANT = BooleanVar(value = opt_data['Opt_in_ANT'])   # reopening the dialog must not reset it
        self.check_opt_in_ANT = Checkbutton(self.frame_Nopt, text = 'Opt. in ANT', variable = self.opt_in_ANT, 
                                   onvalue = True, offvalue = False)
        self.check_opt_in_ANT.pack(side = 'left', expand=True)

        #Frame for Ok button
        self.frame_btn = Frame(self.window)
        self.frame_btn.configure(width=500,height=50)
        self.frame_btn.pack(side = 'bottom', fill = 'both')

        self.ok_btn = Button(self.frame_btn,  text = 'Ok', command = self.ok )
        self.ok_btn.pack(side = 'bottom', expand = True)

        #Setting the current configuration
        self.menu_bethe_top.set(opt_data['Top_Bethe'])
        self.menu_bethe_bottom.set(opt_data['Bottom_Bethe'])
        self.menu_top.set(opt_data['Top'])
        self.menu_bottom.set(opt_data['Bottom'])
        self.menu_mol.set(opt_data['Molecule'])
        self.atom_list = opt_data['Molecule_z_atoms']
        self.menu_chains.set(opt_data['Chains'])
        self.text_Nopt.insert(END, str(opt_data['Opt_steps']))


        self.returner = returner
        self.molecule = molecule

    def mol_choose_if(self, option):
        if option == 'all, some only z':
            subtoplevel_opt(self.molecule, self.aux_mol_choose)
            pass

    def aux_mol_choose(self, zlist):
        self.atom_list = zlist
        
    
    def ok(self):

        self.returner({'Top_Bethe': self.menu_bethe_top.get(), 'Top': self.menu_top.get(), 
                       'Bottom_Bethe': self.menu_bethe_bottom.get(), 'Bottom': self.menu_bottom.get(),
                         'Molecule': self.menu_mol.get(), 'Molecule_z_atoms': self.atom_list, 
                         'Chains': self.menu_chains.get(), 'Opt_steps': int(self.text_Nopt.get()),
                         'Opt_in_ANT': self.check_opt_in_ANT.get()})
        self.window.destroy()

        
class subtoplevel_opt():
    
    def __init__(self, molecule, returner):

        self.window = Toplevel()
        self.window.geometry("500x360")
        self.window.title("Choose z atoms")

        self.data_returner = returner
        self.N = molecule.N

        #Display and write frames
        self.frame_text = Frame(self.window)
        self.frame_text.configure(width=500,height=300)
        self.frame_text.pack(pady = 0, fill = 'both')

        self.textbox_mol = Textbox(self.frame_text, width=480, height= 260, activate_scrollbars=True, 
                                   state = 'normal', font=('Arial', 14))

        #Write the text
        self.textbox_mol.insert('0.0', 'List of atoms in molecule, write index to select: \n \n')
        self.textbox_mol.insert('end', 'Index   Elem   x   y   z  \n')
        i = 0
        for elem, poss in zip(molecule.elements, molecule.poss):
            self.textbox_mol.insert('end', f'{i}   {elem}   {np.round(poss[0],3)}   {np.round(poss[1],3)}   {np.round(poss[2],3)}  \n')
            i+=1
        self.textbox_mol.state = 'disable'
        self.textbox_mol.pack(side='top', expand = True, fill = 'both')

        self.entry_id = Text(self.frame_text, width = 200, height = 2, font=('consolas', 14))
        self.entry_id.pack(side='bottom', expand = True, fill = 'both')
        
        #OK button
        self.frame_btn = Frame(self.window)
        self.frame_btn.configure(width=500,height=50)
        self.frame_btn.pack(side = 'bottom', fill = 'both')

        self.ok_btn = Button(self.frame_btn,  text = 'Ok', command = self.ok )
        self.ok_btn.pack(side = 'bottom', expand = True)


     
    def ok(self):
        self.data_returner(z_atom_indices(self.entry_id.get(), self.N))
        self.window.destroy()
        return
        
class toplevel_grid():
    
    def __init__(self, xmin, xmax, ymin, ymax, z, bottom_electrode, molecule, data_returner):
        self.window = Toplevel()
        self.window.geometry("500x500")
        self.window.title("Grid DFT input asistant")
        
        #Frame for xdata
        self.frame_x = Frame(self.window)
        self.frame_x.configure(width=500,height=20)
        self.frame_x.pack(side = 'top', fill = 'x')
        
        h = 2
        self.label_xfrom = Label(self.frame_x,  text = 'From xmin =', font = ('Arial', 14))
        self.text_xmin = Text(self.frame_x, width = 60, height = h, font=('consolas', 14))
        self.label_xto = Label(self.frame_x,  text = ' to xmax =', font = ('Arial', 14))
        self.text_xmax = Text(self.frame_x, width = 60, height = h, font=('consolas', 14))
        self.label_nx = Label(self.frame_x,  text = ' nx =', font = ('Arial', 14))
        self.text_nx = Text(self.frame_x, width = 24, height = h, font=('consolas', 14))

        self.label_xfrom.pack(side = 'left', expand=True)
        self.text_xmin.pack(side = 'left', expand=True)
        self.label_xto.pack(side = 'left', expand=True)
        self.text_xmax.pack(side = 'left', expand=True)
        self.label_nx.pack(side = 'left', expand=True)
        self.text_nx.pack(side = 'left', expand=True)

        self.text_xmax.insert(END, str(round(xmax, 2)))
        self.text_xmin.insert(END, str(round(xmin, 2)))
        self.text_nx.insert(END, str(2))

        #Frame for ydata
        self.frame_y = Frame(self.window)
        self.frame_y.configure(width=500,height=50)
        self.frame_y.pack(side = 'top', fill = 'x')
        
        self.label_yfrom = Label(self.frame_y,  text = 'From ymin =', font = ('Arial', 14))
        self.text_ymin = Text(self.frame_y, width = 60, height = h, font=('consolas', 14))
        self.label_yto = Label(self.frame_y,  text = ' to ymax =', font = ('Arial', 14))
        self.text_ymax = Text(self.frame_y, width = 60, height = h, font=('consolas', 14))
        self.label_ny = Label(self.frame_y,  text = ' ny =', font = ('Arial', 14))
        self.text_ny = Text(self.frame_y, width = 24, height = h, font=('consolas', 14))

        self.label_yfrom.pack(side = 'left', expand=True)
        self.text_ymin.pack(side = 'left', expand=True)
        self.label_yto.pack(side = 'left', expand=True)
        self.text_ymax.pack(side = 'left', expand=True)
        self.label_ny.pack(side = 'left', expand=True)
        self.text_ny.pack(side = 'left', expand=True)

        self.text_ymax.insert(END, str(round(ymax, 2)))
        self.text_ymin.insert(END, str(round(ymin, 2)))
        self.text_ny.insert(END, str(2))

        #Frame for ok btn
        self.frame_btn = Frame(self.window)
        self.frame_btn.configure(width=500,height=50)
        self.frame_btn.pack(side = 'top', fill = 'both')

        self.ok_btn = Button(self.frame_btn,  text = 'Ok', command = self.ok )
        self.ok_btn.pack(side = 'left', expand = True)


        #Frame for canvas
        self.frame_canvas = Frame(self.window)
        self.frame_canvas.configure(width=500,height=350)
        self.frame_canvas.pack(side = 'top', fill = 'both')
        
        Fig = plt.Figure(figsize=(5, 5), dpi=100)
        self.ax = Fig.add_subplot(111)
        Fig.set_facecolor('#000000')
        self.ax.set_facecolor('#000000')
        self.ax.tick_params(axis='x', colors='white')    
        self.ax.tick_params(axis='y', colors='white')  
        self.ax.spines['left'].set_color('white')
        self.ax.spines['top'].set_color('white') 
        self.ax.spines['right'].set_color('white')
        self.ax.spines['bottom'].set_color('white') 

        self.bottom_electrode = bottom_electrode
        self.molecule = molecule
        
        
        self.canvas = FigureCanvasTkAgg(Fig, master = self.frame_canvas)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(side=TOP, fill=BOTH, expand=1)
        
        
        self.after_process = None
        
        self.xmin, self.xmax, self.nx = 0,0,2
        self.ymin, self.ymax, self.ny = 0,0,2
        self.z = z

        self.data_returner = data_returner
        
    def read_grid(self):
        '''The grid as typed now (the preview refreshes only every 0.5 s and keeps the last valid values).'''
        try:
            x = float(self.text_xmin.get()), float(self.text_xmax.get()), int(self.text_nx.get())
            y = float(self.text_ymin.get()), float(self.text_ymax.get()), int(self.text_ny.get())
        except ValueError:
            raise ValueError('Grid Assistant: x and y limits must be numbers (decimal point, not comma) '
                             'and nx, ny integers.')
        if x[2] < 1 or y[2] < 1:
            raise ValueError('Grid Assistant: nx and ny must be at least 1.')
        return [list(x), list(y), self.z]

    def ok(self):
        self.data_returner(self.read_grid())      # on an error the window stays open to correct it
        self.window.after_cancel(self.after_process)
        self.window.destroy()
        return
        
    def update(self):
        self.ax.clear()
        self.ax.plot(self.bottom_electrode[:,0],self.bottom_electrode[:,1], 'or', markersize = 10)
        self.ax.plot(self.molecule[:,0],self.molecule[:,1], 'ob', markersize = 5)
        
        try:
            self.xmin, self.xmax, self.nx = float(self.text_xmin.get()), float(self.text_xmax.get()), int(self.text_nx.get())
            self.ymin, self.ymax, self.ny = float(self.text_ymin.get()), float(self.text_ymax.get()), int(self.text_ny.get())
        except: pass
        
        x = np.linspace(self.xmin, self.xmax, self.nx)
        y = np.linspace(self.ymin, self.ymax, self.ny)
        X,Y = np.meshgrid(x,y)

        self.ax.plot(X,Y,'g')
        self.ax.plot(X.T, Y.T,'g')
        self.canvas.draw()
        self.canvas.blit()
        self.canvas.flush_events()        
        
        self.after_process = self.window.after(500, self.update)

class toplevel_pull():
    
    def __init__(self, data_returner):
        self.window = Toplevel()
        self.window.geometry("500x200")
        
        self.window.title("Pull electrodes DFT asistant")
        
        #Frame for zdata
        self.frame_z = Frame(self.window)
        self.frame_z.configure(width=500,height=20)
        self.frame_z.pack(pady = 50, fill = 'x')
        
        h = 2
        self.label_dz = Label(self.frame_z,  text = 'gap step dz (A) =', font = ('Arial', 14))
        self.text_dz = Text(self.frame_z, width = 60, height = h, font=('consolas', 14))
        self.label_nz = Label(self.frame_z,  text = '  configurations nz =', font = ('Arial', 14))
        self.text_nz = Text(self.frame_z, width = 24, height = h, font=('consolas', 14))


        self.label_dz.pack(side = 'left', expand=True)
        self.text_dz.pack(side = 'left', expand=True)
        self.label_nz.pack(side = 'left', expand=True)
        self.text_nz.pack(side = 'left', expand=True)

        self.text_dz.insert(END, str(0.5))
        self.text_nz.insert(END, str(5))

        #Frame for checkbutton
        self.frame_chk = Frame(self.window)
        self.frame_chk.configure(width=500,height=50)
        self.frame_chk.pack(side = 'top', fill = 'x')
        
        self.label_both = Label(self.frame_chk,  text = 'Both electrodes', font = ('Arial', 14))
        self.flag_both = BooleanVar()
        self.check_both = Checkbutton(self.frame_chk, text='', variable = self.flag_both, onvalue = True, offvalue = False,
                                      command = self.preview)

        self.label_both.pack(side = 'left', expand=True)
        self.check_both.pack(side = 'left', expand=True)

        self.label_preview = Label(self.window, text = '', font = ('Arial', 12))
        self.label_preview.pack(side = 'top', fill = 'x')
        for entry in (self.text_dz, self.text_nz):
            entry.bind('<KeyRelease>', lambda _: self.preview())

        #Frame for ok btn
        self.frame_btn = Frame(self.window)
        self.frame_btn.configure(width=500,height=50)
        self.frame_btn.pack(side = 'top', fill = 'both')

        self.ok_btn = Button(self.frame_btn,  text = 'Ok', command = self.ok )
        self.ok_btn.pack(side = 'left', expand = True)

        self.data_returner = data_returner
        self.preview()

    def preview(self):
        try:
            dz, nz = float(self.text_dz.get()), int(self.text_nz.get())
        except ValueError:
            self.label_preview.configure(text = 'dz must be a number and nz an integer')
            return
        moves = f'top +{dz/2:g} A, bottom -{dz/2:g} A' if self.flag_both.get() else f'top +{dz:g} A'
        self.label_preview.configure(text = f'{nz} configurations; per step the gap grows {dz:g} A ({moves});'
                                            f' total {dz*(nz-1):g} A')

    def ok(self):
        self.data_returner(float(self.text_dz.get()), int(self.text_nz.get()), self.flag_both.get())
        self.window.destroy()
        return
        
class toplevel_rotate():
    
    def __init__(self, data_returner):
        self.window = Toplevel()
        self.window.geometry("500x500")
        self.window.title("Rotatation DFT asistant")
        
        #Frame for zdata
        self.frame_rot = Frame(self.window)
        self.frame_rot.configure(width=500,height=20)
        self.frame_rot.pack(pady = 50, fill = 'x')
        
        h = 2
        self.label_from = Label(self.frame_rot,  text = 'From ', font = ('Arial', 14))
        self.text_from = Text(self.frame_rot, width = 60, height = h, font=('consolas', 14))
        self.label_to = Label(self.frame_rot,  text = '  to ', font = ('Arial', 14))
        self.text_to = Text(self.frame_rot, width = 24, height = h, font=('consolas', 14))
        self.label_by = Label(self.frame_rot,  text = '  step (deg)', font = ('Arial', 14))
        self.text_by = Text(self.frame_rot, width = 24, height = h, font=('consolas', 14))


        self.label_from.pack(side = 'left', expand=True)
        self.text_from.pack(side = 'left', expand=True)
        self.label_to.pack(side = 'left', expand=True)
        self.text_to.pack(side = 'left', expand=True)
        self.label_by.pack(side = 'left', expand=True)
        self.text_by.pack(side = 'left', expand=True)

        self.text_from.insert(END, str(0))
        self.text_to.insert(END, str(90))
        self.text_by.insert(END, str(15))

        self.label_preview = Label(self.window, text = '', font = ('Arial', 12))
        self.label_preview.pack(side = 'top', fill = 'x')
        for entry in (self.text_from, self.text_to, self.text_by):
            entry.bind('<KeyRelease>', lambda _: self.preview())
        self.preview()

        #Frame for checkbutton
        self.frame_chk_top = Frame(self.window)
        self.frame_chk_top.configure(width=500,height=50)
        self.frame_chk_top.pack(side = 'top', fill = 'x')
        
        self.flag_top = BooleanVar()
        self.check_top = Checkbutton(self.frame_chk_top, text = 'Top electrode', variable = self.flag_top, onvalue = True, offvalue = False)
        self.check_top.pack(side = 'left', expand=True)

        self.frame_chk_mol = Frame(self.window)
        self.frame_chk_mol.configure(width=500,height=50)
        self.frame_chk_mol.pack(side = 'top', fill = 'x')
        
        self.flag_mol = BooleanVar()
        self.check_mol = Checkbutton(self.frame_chk_mol, text = 'Molecule', variable = self.flag_mol, onvalue = True, offvalue = False)
        self.check_mol.pack(side = 'left', expand=True)

        self.frame_chk_bottom = Frame(self.window)
        self.frame_chk_bottom.configure(width=500,height=50)
        self.frame_chk_bottom.pack(side = 'top', fill = 'x')
        
        self.flag_bottom = BooleanVar()
        self.check_bottom = Checkbutton(self.frame_chk_bottom, text = 'Bottom electrode', variable = self.flag_bottom, onvalue = True, offvalue = False)
        self.check_bottom.pack(side = 'left', expand=True)

        self.frame_chk_SOC = Frame(self.window)
        self.frame_chk_SOC.configure(width=500,height=50)
        self.frame_chk_SOC.pack(side = 'top', fill = 'x')
        
        self.flag_SOC = BooleanVar()
        self.check_SOC = Checkbutton(self.frame_chk_SOC, text = 'SOC', variable = self.flag_SOC, onvalue = True, offvalue = False)
        self.check_SOC.pack(side = 'left', expand=True)

        #Frame for ok btn
        self.frame_btn = Frame(self.window)
        self.frame_btn.configure(width=500,height=50)
        self.frame_btn.pack(side = 'top', fill = 'both')

        self.ok_btn = Button(self.frame_btn,  text = 'Ok', command = self.ok )
        self.ok_btn.pack(side = 'left', expand = True)
        
        self.data_returner = data_returner
        
    def preview(self):
        try:
            angles = rotation_angles(float(self.text_from.get()), float(self.text_to.get()), float(self.text_by.get()))
        except ValueError as e:
            self.label_preview.configure(text = str(e).replace('Rotation Assistant: ', ''))
            return
        shown = ', '.join(f'{a:g}' for a in angles[:8]) + (f', ..., {angles[-1]:g}' if len(angles) > 8 else '')
        note = rotation_note(float(self.text_to.get()), angles)
        self.label_preview.configure(text = f'{len(angles)} configurations: {shown} deg (from the current orientation)'
                                     + (f'\n{note}' if note else ''))

    def ok(self):
        self.data_returner(float(self.text_from.get()), float(self.text_to.get()), float(self.text_by.get()),
                           self.flag_top.get(), self.flag_mol.get(), self.flag_bottom.get(), self.flag_SOC.get())
        self.window.destroy()
        return


class toplevel_summary():
    '''Shows what an export will write; Generate writes it, Cancel writes nothing.'''

    def __init__(self, text, on_generate):
        self.window = Toplevel()
        self.window.geometry('760x560')
        self.window.title('Export summary')
        self.on_generate = on_generate

        self.textbox = Textbox(self.window, font = ('consolas', 12), wrap = 'word')
        self.textbox.pack(side = 'top', expand = True, fill = 'both', padx = 8, pady = 8)
        self.textbox.insert('0.0', text)
        self.textbox.tag_config('warning', foreground = '#d03030')
        for i, line in enumerate(text.split('\n'), start = 1):
            if line.startswith('  !'):
                self.textbox.tag_add('warning', f'{i}.0', f'{i}.end')
        self.textbox.configure(state = 'disabled')

        self.frame_btn = Frame(self.window)
        self.frame_btn.pack(side = 'bottom', fill = 'x', pady = 8)
        self.generate_btn = Button(self.frame_btn, text = 'Generate', command = self.generate)
        self.generate_btn.pack(side = 'left', expand = True)
        self.cancel_btn = Button(self.frame_btn, text = 'Cancel', command = self.close)
        self.cancel_btn.pack(side = 'left', expand = True)
        self.grab_job = self.window.after(100, self.window.grab_set)   # modal: the junction cannot change meanwhile

    def close(self):
        self.window.after_cancel(self.grab_job)
        self.window.destroy()

    def generate(self):
        self.close()
        return self.on_generate()


class toplevel_site_config():
    '''Read-only view of USER_CONF.txt as ANT.UI understood it, with a reload button.'''

    def __init__(self):
        self.window = Toplevel()
        self.window.geometry('700x520')
        self.window.title('Site configuration (USER_CONF.txt)')

        self.textbox = Textbox(self.window, font = ('consolas', 12), wrap = 'word')
        self.textbox.pack(side = 'top', expand = True, fill = 'both', padx = 8, pady = 8)

        self.frame_btn = Frame(self.window)
        self.frame_btn.pack(side = 'bottom', fill = 'x', pady = 8)
        Button(self.frame_btn, text = 'Open USER_CONF.txt', command = lambda: open_in_system(os.path.abspath('USER_CONF.txt'))).pack(side = 'left', expand = True)
        Button(self.frame_btn, text = 'Reload', command = self.reload).pack(side = 'left', expand = True)
        Button(self.frame_btn, text = 'Close', command = self.window.destroy).pack(side = 'left', expand = True)
        self.show()

    def show(self):
        lines = [f'File: {os.path.abspath("USER_CONF.txt")}', '']
        for key, value in UserInfo.items():
            value = str(value).rstrip('\n')
            if '\n' in value:
                lines += [f'{key}:'] + [f'    {l}' for l in value.split('\n')]
            else:
                lines.append(f'{key}: {value}')
        warnings = site_config_warnings()
        lines += [''] + ([f'  ! {w}' for w in warnings] if warnings else ['No problems found.'])
        self.textbox.configure(state = 'normal')
        self.textbox.delete('0.0', 'end')
        self.textbox.insert('0.0', '\n'.join(lines))
        self.textbox.tag_config('warning', foreground = '#d03030')
        for i, line in enumerate(lines, start = 1):
            if line.startswith('  !'):
                self.textbox.tag_add('warning', f'{i}.0', f'{i}.end')
        self.textbox.configure(state = 'disabled')

    def reload(self):
        load_user_conf()
        self.show()


class tkinter_window():
    global root, ax, fig
     
    def __init__(self):
        self.after_process = None
        self.drawn_scene = None
        self.grid = None

        #Frame for choosing electrodes
        self.frame_label_combo_elec = Frame(root)
        self.frame_label_combo_elec.configure(width=720,height=100)
        self.frame_label_combo_elec.pack(pady = 0, fill = 'both')
        
        self.frame_combo_elec = Frame(root)
        self.frame_combo_elec.configure(width=720,height=100)
        self.frame_combo_elec.pack(pady = 10, fill = 'both')
        
        
        #Top
        self.label_combo_top = Label(self.frame_label_combo_elec,  text = 'Top Electrode', font = ('Arial', 16))
        self.combo_top_elem = Combobox(self.frame_combo_elec, state="readonly", values = Electrode_elem, justify='center', text_color='black', width=70)
        self.combo_top_type = Combobox(self.frame_combo_elec, state="readonly", values = List_from_dir('ElectrodesDFT','xyz'), justify='center', text_color='black')
        
        self.label_combo_top.pack(side = 'left', expand = True)
        self.combo_top_type.pack(side = 'left', expand = True)
        self.combo_top_elem.pack(side = 'left', expand = True)
        
        self.combo_top_elem.set('Au')
        self.combo_top_type.set('Point_FCC_[111]')
        
        self.up_electrode = xyz_object('ElectrodesDFT/Point_FCC_[111].xyz')

        
        #Bottom
        self.label_combo_bottom = Label(self.frame_label_combo_elec,  text = 'Bottom Electrode', font = ('Arial', 16))
        self.combo_bottom_elem = Combobox(self.frame_combo_elec, state="readonly", values = Electrode_elem, justify='center', text_color='black', width=70)
        self.combo_bottom_type = Combobox(self.frame_combo_elec, state="readonly", values = List_from_dir('ElectrodesDFT','xyz'), justify='center', text_color='black')
        
        self.label_combo_bottom.pack(side = 'right', expand = True)
        self.combo_bottom_type.pack(side = 'left', expand = True)
        self.combo_bottom_elem.pack(side = 'left', expand = True)
        
        self.combo_bottom_elem.set('Au')
        self.combo_bottom_type.set('Point_FCC_[111]')
        
        self.down_electrode = place_bottom_electrode(xyz_object('ElectrodesDFT/Point_FCC_[111].xyz'))


        #Frame 0 for title of Electrode controls
        self.frame_0 = Frame(root)
        self.frame_0.configure(width=720,height=100)
        self.frame_0.pack(pady = 30, fill = 'both')

        self.label_electrode = Label(self.frame_0,  text = 'Top electrode controls', font = ('Arial', 16))
        self.label_electrode.pack(fill = 'x')
        
        #Frames 1 and 25
        self.top_controls = object_controls(self.up_electrode, self.frame_0)
        self.top_controls.slider_z.set(20) #For a cleaner initial view
        
        
        #Frame for choosing molecule
        self.frame_label_combo = Frame(root)
        self.frame_label_combo.configure(width=720,height=100)
        self.frame_label_combo.pack(side = 'top', fill = 'both')
        
        self.frame_combo = Frame(root)
        self.frame_combo.configure(width=720,height=100)
        self.frame_combo.pack(side = 'top', fill = 'both')

        self.label_combo = Label(self.frame_label_combo,  text = 'Molecule', font = ('Arial', 16))
        self.combo = Combobox(self.frame_combo, state="readonly", values=List_from_dir('Molecules','xyz'), justify='center' , text_color='black', width=400)
        self.label_combo.pack(side = 'left', expand = True)
        self.combo.pack(side = 'left', expand = True)
        init_mol = List_from_dir('Molecules','xyz')[0]
        self.combo.set(init_mol)

        self.molecule = xyz_object(f'Molecules/{init_mol}.xyz')

        #Optimization options
        self.opt_data = {'Top_Bethe': 'fix', 'Top': 'fix', 'Bottom_Bethe': 'fix', 'Bottom': 'fix',
                         'Molecule': 'fix', 'Molecule_z_atoms': [], 'Chains': 'none', 'Opt_steps': 10,
                         'Opt_in_ANT': False}

        self.btn_opt = Button(self.frame_combo,  text = 'Optimization Options', command = self.opt_toplevel)
        self.btn_opt.pack(side = 'right', expand = True)


        #self.flag_opt = BooleanVar()
        #self.check_opt = Checkbutton(self.frame_combo, variable = self.flag_opt, onvalue = True, offvalue = False, text='Optimize molecule')
        #self.check_opt.pack(side = 'right', expand=True)

        #Frame 3 for title of Molecule controls       
        self.frame_3 = Frame(root)
        self.frame_3.configure(width=720,height=100)
        self.frame_3.pack(side = 'top', fill = 'both')

        self.label_electrode = Label(self.frame_3,  text = 'Molecule controls', font = ('Arial', 16))
        self.label_electrode.pack(fill = 'x')
        
        #Frames 4 and 5
        self.mol_controls = object_controls(self.molecule, self.frame_3)
        
        #Frame for DFT options
        self.frame_DFT_opts = Frame(root)
        self.frame_DFT_opts.configure(width=720,height=100)
        self.frame_DFT_opts.pack(side = 'top', fill = 'both')
        
        self.DFT_opts = {'Functional': 'HSE06', 'Shell': 'Close Shell', 'DFTU': False, 'EABS': False}
        
        self.combo_funct = Combobox(self.frame_DFT_opts, state="readonly", command=self.update_DFT,
                                    values = [x for x in Functionals.keys()], justify='center', text_color='black', width=100)
        self.combo_shell = Combobox(self.frame_DFT_opts, state="readonly", command=self.update_DFT,
                                    values = [x for x in Shell.keys()], justify='center', text_color='black', width=140)

        self.combo_shell.pack(side = 'left', expand = True)
        self.combo_shell.set('Close Shell')
        self.combo_funct.pack(side = 'left', expand = True)
        self.combo_funct.set('HSE06')
        
        self.DFT_U = BooleanVar()
        self.check_U = Checkbutton(self.frame_DFT_opts, text = 'DFT+U', variable = self.DFT_U, 
                                   onvalue = True, offvalue = False, command=self.upt_dft_chk,)
        self.check_U.pack(side = 'left', expand=True)

        self.EABS = BooleanVar()
        self.check_EABS = Checkbutton(self.frame_DFT_opts, text = 'Abs. Energy', variable = self.EABS,
                                   onvalue = True, offvalue = False, command=self.upt_dft_chk,)
        self.check_EABS.pack(side = 'left', expand=True)

        # Charge and multiplicity: empty = automatic, from the electron count after ECP cores
        self.frame_spin = Frame(root)
        self.frame_spin.pack(side = 'top', fill = 'x', pady = 4)
        Label(self.frame_spin, text = 'Charge', font = ('Arial', 12)).pack(side = 'left', expand = True)
        self.entry_charge = Text(self.frame_spin, width = 60, placeholder_text = 'auto')
        self.entry_charge.pack(side = 'left', expand = True)
        Label(self.frame_spin, text = 'Multiplicity', font = ('Arial', 12)).pack(side = 'left', expand = True)
        self.entry_mult = Text(self.frame_spin, width = 60, placeholder_text = 'auto')
        self.entry_mult.pack(side = 'left', expand = True)
        Label(self.frame_spin, text = '(empty = automatic)', font = ('Arial', 11)).pack(side = 'left', expand = True)

        #Frame with the buttons for assintant tools
        self.frame_assis = Frame(root)
        self.frame_assis.configure(width=720,height=200)
        self.frame_assis.pack(pady = 25, fill = 'both')

        self.btn_grid = Button(self.frame_assis,  text = 'Grid Assistant', command = self.grid_toplevel)
        self.btn_rotate = Button(self.frame_assis,  text = 'Rotation Assistant', command = self.rotate_toplevel)
        self.btn_pull = Button(self.frame_assis,  text = 'Pull Assistant', command = self.pull_toplevel)

        self.btn_grid.pack(side = 'left', expand = True)
        self.btn_rotate.pack(side = 'left', expand = True)
        self.btn_pull.pack(side = 'left', expand = True)

        #Frame with the buttons for output creation
        self.frame_btn = Frame(root)
        self.frame_btn.configure(width=720,height=200)
        self.frame_btn.pack(side = 'bottom', fill = 'both')
        
        self.xyz_btn = Button(self.frame_btn,  text = 'Create xyz', command = self.create_xyz)
        self.xyz_btn.pack(side = 'left', expand = True)
        
        self.ant_btn = Button(self.frame_btn,  text = 'Create ANT', command = self.create_ant)
        self.ant_btn.pack(side = 'left', expand = True)
        
        #self.reax_btn = Button(self.frame_btn,  text = 'REAX Input', command = self.create_reax)
        #self.reax_btn.pack(side = 'right', expand = True)
        
        if SOC_FLAG:
            self.soc_btn = Button(self.frame_btn,  text = 'SOC ANT', command = self.create_soc)
            self.soc_btn.pack(side = 'left', expand = True)

        self.u_btn = Button(self.frame_btn,  text = 'Get U', command = self.get_u)
        self.u_btn.pack(side = 'left', expand = True)

        self.status = Label(root, text = '', font = ('Arial', 12))
        self.status.pack(side = 'bottom', fill = 'x')

        #Frame for the output folder, site configuration and summary switch
        self.output_root = UserInfo['OUTPUTDIR']
        self.frame_output = Frame(root)
        self.frame_output.pack(side = 'bottom', fill = 'x', pady = 6)
        Label(self.frame_output, text = 'Output folder:', font = ('Arial', 12)).pack(side = 'left', padx = 6)
        self.label_output = Label(self.frame_output, text = self.output_root, font = ('Arial', 12), anchor = 'w')
        self.label_output.pack(side = 'left', expand = True, fill = 'x')
        Button(self.frame_output, text = 'Change...', width = 80, command = self.choose_output_root).pack(side = 'left', padx = 4)
        Button(self.frame_output, text = 'Site config', width = 80, command = toplevel_site_config).pack(side = 'left', padx = 4)
        self.confirm_export = BooleanVar(value = True)
        Checkbutton(self.frame_output, text = 'Summary first', variable = self.confirm_export,
                    onvalue = True, offvalue = False).pack(side = 'left', padx = 4)
        self.summary_window = None

    def choose_output_root(self):
        from tkinter import filedialog
        folder = filedialog.askdirectory(initialdir = os.path.abspath(self.output_root), title = 'Folder for new calculations')
        if folder:
            self.set_output_root(folder)

    def set_output_root(self, folder):
        self.output_root = folder
        self.label_output.configure(text = folder)

    def read_charge_fields(self):
        self.DFT_opts['Charge'] = optional_int(self.entry_charge.get(), 'Charge')
        self.DFT_opts['Multiplicity'] = optional_int(self.entry_mult.get(), 'Multiplicity')
        if self.DFT_opts['Multiplicity'] is not None and self.DFT_opts['Multiplicity'] < 1:
            raise ValueError('Multiplicity must be 1 or larger.')

    def export(self, create, *args, kind, params = None):
        '''Describe the export, show the summary (if enabled) and write it to <output folder>/<molecule>-NNNN.'''
        self.read_charge_fields()
        objs = [self.down_electrode, self.molecule, self.up_electrode]
        if kind == 'xyz':
            lines, warnings = describe_export(objs, 'xyz')
        else:
            lines, warnings = describe_export(objs, kind, self.opt_data, self.DFT_opts, params)
        write = lambda: self.write_export(create, args, lines, warnings)
        if self.confirm_export.get():
            preview = summary_text(lines, warnings, f'{self.output_root}/{self.molecule.name.replace(" ", "_")}-NNNN', f'v{__version__}')
            self.summary_window = toplevel_summary(preview, write)
            return None
        return write()

    def write_export(self, create, args, lines, warnings):
        '''Run one generator into a new folder and check the result. On any error the half-written
        folder is removed and the error is shown.'''
        os.makedirs(self.output_root, exist_ok = True)
        name = next_output_name(self.molecule.name.replace(' ', '_'), self.output_root)
        Dir = f'{self.output_root}/{name}'
        mkdir(Dir)
        objs = [self.down_electrode, self.molecule, self.up_electrode]
        try:
            create(objs, Dir, name, *args)
            n_steps = verify_output(Dir)
            with open(f'{Dir}/ANTUI_summary.txt', 'w') as out:
                out.write(summary_text(lines, warnings, Dir, f'v{__version__}'))
        except Exception:
            shutil.rmtree(Dir, ignore_errors = True)
            raise
        self.status.configure(text = f'Created {Dir}' + (f' ({n_steps} configurations)' if n_steps else '')
                                     + (f' - {len(warnings)} warning(s), see ANTUI_summary.txt' if warnings else ''))
        return Dir

    def create_xyz(self):
        return self.export(Create_xyz_output, kind = 'xyz')

    def create_ant(self):
        return self.export(Create_output, self.opt_data, self.DFT_opts, kind = 'ANT')

    def create_reax(self):
        return self.export(Create_reax_output, kind = 'xyz')

    def check_soc(self):
        missing = soc_unavailable([self.down_electrode, self.molecule, self.up_electrode])
        if missing:
            raise ValueError(f'No SOC factors for {", ".join(missing)}: SOC inputs can be written for '
                             f'{", ".join(SOC_PARAMS)} only.')

    def create_soc(self):
        self.check_soc()
        return self.export(Create_output_soc, self.opt_data, self.DFT_opts, kind = 'SOC')

    def get_u(self):
        return self.export(Create_getU_output, self.DFT_opts, kind = 'getU')
    
    def update_opt_options(self, opt_data):
        self.opt_data = opt_data

    def opt_toplevel(self):
        toplevel_opt(self.opt_data, self.molecule, self.update_opt_options)

    def grid_toplevel(self):
        temp = find_center(self.up_electrode.true_coordinates())
        
        tpg = toplevel_grid(-abs(temp[0]), abs(temp[0]), -abs(temp[1]), abs(temp[1]), temp[2],
                      self.down_electrode.true_coordinates(), self.molecule.true_coordinates(), self.create_grid_dft)
        tpg.update()

    def create_grid_dft(self, grid):
        return self.export(Create_grid_output, grid, self.opt_data, self.DFT_opts, kind = 'grid', params = {'grid': grid})

    def pull_toplevel(self):
        toplevel_pull(self.create_pull_dft)

    def create_pull_dft(self, dz, nz, both):
        if nz < 1 or dz == 0:
            raise ValueError('Pull Assistant: nz must be at least 1 and dz must not be 0.')
        return self.export(Create_pull_output, dz, nz, both, self.opt_data, self.DFT_opts,
                           kind = 'pull', params = {'dz': dz, 'nz': nz, 'both': both})

    def rotate_toplevel(self):
        toplevel_rotate(self.create_rot_dft)

    def create_rot_dft(self, frm, to, by, top, mol, bottom, SOC):
        angles = rotation_angles(frm, to, by)
        if SOC:
            self.check_soc()
        boolean_data = (bottom, mol, top)
        return self.export(Create_rot_output, angles, boolean_data, SOC, self.opt_data, self.DFT_opts,
                           kind = 'rotation', params = {'angles': angles, 'components': boolean_data, 'soc': SOC,
                                                        'note': rotation_note(to, angles)})
    
    def upt_dft_chk(self): self.update_DFT(None)
    def update_DFT(self, _):
        self.DFT_opts['Functional'] = self.combo_funct.get()
        self.DFT_opts['Shell'] = self.combo_shell.get()
        self.DFT_opts['EABS'] = self.EABS.get()

        self.DFT_opts['DFTU'] = self.DFT_U.get()
        # configure(state=...): customtkinter ignores widget['state'] = ...
        if self.DFT_opts['Functional'] not in self.molecule.U.keys():
            self.check_U.deselect()
            if self.check_U.cget('state') != DISABLED:
                self.check_U.configure(state = DISABLED)
            self.DFT_opts['DFTU'] = False
        elif self.check_U.cget('state') != NORMAL:
            self.check_U.configure(state = NORMAL)
        return

    def scene(self):
        '''What the viewer shows.'''
        return [(obj.name, tuple(obj.elements), tuple(obj.spatial_coords), tuple(obj.euler_angles))
                for obj in (self.molecule, self.up_electrode, self.down_electrode)]

    def load_selected(self, combo, current, route):
        '''Read the file chosen in a combobox. If it cannot be read, put the combobox back on the current
        object (so the error is shown once, not every cycle) and raise.'''
        try:
            return xyz_object(f'{route}/{combo.get()}.xyz')
        except Exception:
            combo.set(current.name)
            raise

    def Update(self):
        # Always reschedule: an error here (e.g. an unreadable molecule file) used to stop the refresh loop
        try:
            self.refresh()
        finally:
            self.after_process = root.after(500, self.Update)

    def refresh(self):
        if self.molecule.name != self.combo.get():
            molecule = self.load_selected(self.combo, self.molecule, 'Molecules')   # before removing the old controls
            self.mol_controls.destroy()
            self.molecule = molecule
            self.mol_controls = object_controls(self.molecule, self.frame_3)
            # z-only atoms are indices of the previous molecule
            self.opt_data = dict(self.opt_data, Molecule_z_atoms = [])

        if self.up_electrode.elements[0] != self.combo_top_elem.get():
            self.up_electrode.change_elem(self.combo_top_elem.get())

        if self.up_electrode.name != self.combo_top_type.get():
            electrode = self.load_selected(self.combo_top_type, self.up_electrode, 'ElectrodesDFT')
            self.top_controls.destroy()
            self.up_electrode = electrode
            self.top_controls = object_controls(self.up_electrode, self.frame_0)

        if self.down_electrode.elements[0] != self.combo_bottom_elem.get():
            self.down_electrode.change_elem(self.combo_bottom_elem.get())

        if self.down_electrode.name != self.combo_bottom_type.get():
            self.down_electrode = place_bottom_electrode(self.load_selected(self.combo_bottom_type, self.down_electrode, 'ElectrodesDFT'))

        if SOC_FLAG:
            # configure(state=...): customtkinter ignores widget['state'] = ...
            state = DISABLED if soc_unavailable([self.down_electrode, self.molecule, self.up_electrode]) else NORMAL
            if self.soc_btn.cget('state') != state:
                self.soc_btn.configure(state = state)

        self.update_DFT(None)
        self.mol_controls.update()
        self.top_controls.update()

        # A redraw blocks the window for a few tenths of a second, so only when the junction changed: on every
        # cycle, dragging the window jumped and could snap back. Drawing on a closed viewer crashes Tk.
        scene = self.scene()
        if scene != self.drawn_scene and plt.fignum_exists(fig.number):
            self.drawn_scene = scene
            ax.clear()
            self.molecule.plot_object(ax)
            self.up_electrode.plot_object(ax)
            self.down_electrode.plot_object(ax)
            set_axes_equal(ax)
            fig.canvas.draw()

#%% MAIN

def show_error(exc_type, exc_value, exc_tb):
    '''Tk swallows callback errors (invisible in the windowed build): show them instead.'''
    traceback.print_exception(exc_type, exc_value, exc_tb)
    messagebox.showerror('ANT.UI error', f'{exc_type.__name__}: {exc_value}\n\nNo output was kept for this request.'
                         '\nFull details are printed in the console.')

def main():
    global root, ax, fig
    # root first: Toplevel() and BooleanVar() without a master attach to the first Tk window of the process
    root = customtkinter.CTk()
    root.title(f'ANT.UI v{__version__}')
    root.geometry('720x800')
    root.report_callback_exception = show_error
    root.protocol('WM_DELETE_WINDOW', root.quit)    # the Tk loop would otherwise run until the viewer is closed too

    # Tk viewer, always: matplotlib picks Qt when it is installed, and Qt's event loop then runs Tk's timers
    # inside fig.canvas.flush_events(), which aborts Python (seen when dragging this window)
    plt.switch_backend('TkAgg')
    fig = plt.figure(figsize = (8,8))
    fig.patch.set_facecolor(bg_color)

    ax = plt.subplot(projection='3d')
    # not plt.ion(): Update draws by itself, and an automatic redraw left pending crashes Tk if the viewer is closed
    plt.show(block = False)

    a = tkinter_window()
    a.Update()
    root.mainloop()
    return

def call_back_dft(rt, axes, figure):
    global root, ax, fig
    
    root = rt
    ax = axes
    fig = figure
    
    a = tkinter_window()
    a.Update()
    return a

    

if __name__ == '__main__': main()




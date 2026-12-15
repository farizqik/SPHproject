"""Synchronized multi-case EWCSPH comparison — run: python ewcsph_compare_viewer.py"""
from __future__ import annotations
import argparse
import sys
import subprocess
from functools import lru_cache
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import numpy as np
from matplotlib.figure import Figure
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import imageio.v2 as imageio
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg,NavigationToolbar2Tk
from ewcsph_core import Case,FIELD_NAMES,radial_profile,read_particles
from ewcsph_gui import MultiFolderDialog,add_figure,draw_field,folder_information,journal_axes,launch_viewer

class AvailableFramesCase(Case):
    """Read real snapshots independently of the result folder's *name*.

    Renaming a folder BEFORE opening the viewer is fully supported: select its
    new location and files are discovered from their contents. If a folder is
    renamed WHILE the viewer is running, ask for its new location and remap
    the same saved frame filenames, without requiring the old folder name.
    """

    def read(self, i):
        if not self.frames:
            raise FileNotFoundError(f'No EWCSPH snapshots available in {self.folder}')
        i = max(0, min(int(i), len(self.frames)-1))
        requested_time = self.frames[i].time
        path = self.frames[i].file

        # Explicit existence check: cached results must not conceal a renamed
        # or deleted folder, and all future loads should use its current path.
        if not path.is_file():
            if not self.folder.is_dir():
                self._select_renamed_folder()
            self._refresh_saved_files()
            i = int(np.argmin(np.abs(self.times - requested_time)))
            path = self.frames[i].file
        return self._read_path(path)

    def _select_renamed_folder(self):
        old_folder = self.folder
        parent = tk._default_root
        new_folder = filedialog.askdirectory(
            parent=parent, mustexist=True,
            title=('Simulation folder moved or renamed: select its current folder'),
            initialdir=str(old_folder.parent if old_folder.parent.is_dir() else Path.home()),
        )
        if not new_folder:
            raise FileNotFoundError(
                f'The original result folder no longer exists: {old_folder}. '
                'Use Change Folders to select its current location.'
            )
        new_folder = Path(new_folder).expanduser().resolve()
        if not (new_folder / 'SimulationConstants.csv').is_file():
            raise FileNotFoundError(
                f'The selected folder is not an EWCSPH result folder: {new_folder}'
            )
        # The geometry is already loaded. We only relocate the saved results;
        # users changing to a *different simulation* should use Change Folders.
        self.folder = new_folder
        self.frames = [type(f)(f.time, new_folder / f.file.name)
                       for f in self.frames]
        self._read_path.cache_clear()
        print(f'[EWCSPH] Renamed folder: {old_folder} -> {new_folder}',flush=True)

    def _refresh_saved_files(self):
        """Rebuild paths from files actually present in the CURRENT folder."""
        from ewcsph_core import TIME_RE, FrameInfo
        candidates=[]
        for path in self.folder.glob('EWCSPH_hdp_*_t_*.csv'):
            match = TIME_RE.fullmatch(path.name)
            if match:
                try:
                    h, t = float(match[1]), float(match[2])
                    if abs(h-self.hdp) < 1e-10 * max(1.,abs(self.hdp)):
                        candidates.append((t,path))
                except ValueError:
                    pass
        if not candidates:
            raise FileNotFoundError(
                f'No EWCSPH timestep CSVs found in {self.folder}. '
                'Check the selected folder or use Change Folders.'
            )
        by_time={}
        for t,path in sorted(candidates):
            by_time.setdefault(t,path)
        self.frames=[FrameInfo(t,path) for t,path in by_time.items()]
        self.times=np.asarray([f.time for f in self.frames],dtype=float)
        self._read_path.cache_clear()

    @staticmethod
    @lru_cache(maxsize=24)
    def _read_path(path):
        return read_particles(path)


def reorder_case_folders(parent, folders, title='Arrange comparison cases'):
    """Let users choose the panel order without changing their dataset folders.

    Returns a reordered list, or None when the dialog is cancelled.
    """
    folders=list(folders)
    if not folders:
        return []
    dialog=tk.Toplevel(parent)
    dialog.title(title)
    dialog.geometry('850x465')
    dialog.minsize(560,320)
    dialog.transient(parent)
    dialog.grab_set()
    result=[None]

    ttk.Label(dialog, text='Select a case, then Move up / Move down to set the plot order.',
              padding=(12,10)).pack(anchor='w')
    content=ttk.Frame(dialog,padding=(12,0,12,8))
    content.pack(fill='both',expand=True)
    listing=tk.Listbox(content,selectmode='browse',exportselection=False,
                       font=('Consolas',10))
    vertical=ttk.Scrollbar(content,orient='vertical',command=listing.yview)
    horizontal=ttk.Scrollbar(content,orient='horizontal',command=listing.xview)
    listing.configure(yscrollcommand=vertical.set,xscrollcommand=horizontal.set)
    listing.grid(row=0,column=0,sticky='nsew')
    vertical.grid(row=0,column=1,sticky='ns')
    horizontal.grid(row=1,column=0,sticky='ew')
    content.columnconfigure(0,weight=1)
    content.rowconfigure(0,weight=1)
    def refresh(selected=0):
        listing.delete(0,'end')
        for i, folder in enumerate(folders,1):
            listing.insert('end',f'{i:02d}.  {folder}')
        if folders:
            selected=max(0,min(selected,len(folders)-1))
            listing.selection_set(selected)
            listing.activate(selected)
            listing.see(selected)
    def move(amount):
        sel=listing.curselection()
        if not sel:return
        index=sel[0]
        new=index+amount
        if new<0 or new>=len(folders):return
        folders[index],folders[new]=folders[new],folders[index]
        refresh(new)
    actions=ttk.Frame(dialog,padding=(10,4,10,8))
    actions.pack(fill='x')
    ttk.Button(actions,text='Move up  ↑',command=lambda:move(-1)).pack(side='left',padx=4)
    ttk.Button(actions,text='Move down  ↓',command=lambda:move(1)).pack(side='left',padx=4)
    def accept():
        result[0]=list(folders)
        dialog.destroy()
    def cancel():dialog.destroy()
    ttk.Button(actions,text='Cancel',command=cancel).pack(side='right',padx=4)
    ttk.Button(actions,text='Apply case order',command=accept).pack(side='right',padx=4)
    listing.bind('<Alt-Up>',lambda e:move(-1))
    listing.bind('<Alt-Down>',lambda e:move(1))
    dialog.protocol('WM_DELETE_WINDOW',cancel)
    refresh()
    listing.focus_set()
    parent.wait_window(dialog)
    return result[0]


class CompareViewer:
    def __init__(self,root,folders):
        self.root=root;root.title('EWCSPH — Multi-Case Comparison');root.geometry('1450x920')
        self.cases=[AvailableFramesCase(folder) for folder in folders]
        # Synchronize to the SHORTEST saved simulation, not a fabricated
        # fixed 0.1-s timeline. This also supports different CSV save intervals.
        # Intersect the actual time coverage first in case starts differ.
        self.time_start=max(float(c.times[0]) for c in self.cases)
        self.time_end=min(float(c.times[-1]) for c in self.cases)
        if self.time_end < self.time_start:
            raise ValueError('Selected simulations have no overlapping saved time interval')
        shortest_case=min(self.cases, key=lambda c: float(c.times[-1]))
        tolerance=1e-9*max(1.0,abs(self.time_end))
        usable=np.asarray(shortest_case.times,dtype=float)
        usable=usable[(usable >= self.time_start-tolerance) &
                      (usable <= self.time_end+tolerance)]
        if not len(usable):
            raise ValueError('The shortest simulation has no saved frames in the common time interval')
        self.times=usable[:1201].copy()  # genuine timestamps from C++ CSV output
        print(f'[EWCSPH] Common interval: {self.time_start:g} to '
              f'{self.time_end:g} s; using {len(self.times)} actual frames '
              f'from shortest run: {shortest_case.folder.name}',flush=True)
        self.i=0;self.playing=False;self.after_id=None;self.exporting=False
        self.field=tk.StringVar(value='vorticity');self.psi=tk.BooleanVar(value=True)
        self.near=tk.BooleanVar(value=True);self.spacing=tk.StringVar(value='0.06')
        self.source=tk.StringVar(value='velocity');self.fps=tk.StringVar(value='10')
        self.layout=tk.StringVar(value='Auto');self.show_wall=tk.BooleanVar(value=True)
        self.xmin=tk.StringVar(value='-10');self.xmax=tk.StringVar(value='10')
        self.ymin=tk.StringVar(value='-1.3');self.ymax=tk.StringVar(value='1.3')
        self.cmin=tk.StringVar(value='');self.cmax=tk.StringVar(value='')
        self.window_width=tk.StringVar(value='1450');self.window_height=tk.StringVar(value='920')
        self.limits={};self._drawing=False;self._suspend_slider=False
        self.show_contours_play=tk.BooleanVar(value=False);self.play_stride=tk.StringVar(value='4')
        self._axes=[];self._shape=None;self._bar=None;self._cax=None;self._settings_after=None
        self.radial_field=tk.StringVar(value='velocity')
        self.radial_angle=tk.StringVar(value='90')
        self.radial_xmin=tk.StringVar(value='')
        self.radial_xmax=tk.StringVar(value='')
        self.radial_ymin=tk.StringVar(value='')
        self.radial_ymax=tk.StringVar(value='')
        self.radial_show_exact=tk.BooleanVar(value=True)
        self._radial_axes=[];self._radial_signature=None
        menus=tk.Menu(root);root.configure(menu=menus)
        filemenu=tk.Menu(menus,tearoff=False);menus.add_cascade(label='File',menu=filemenu)
        filemenu.add_command(label='Change result folders…',command=self.change_folders)
        filemenu.add_command(label='Open new comparison…',command=self.open_new_viewer)
        filemenu.add_separator()
        filemenu.add_command(label='Export PNG',command=self.save_png)
        filemenu.add_command(label='Export MP4',command=self.save_mp4)
        menus.add_command(label='Show full folder names',command=lambda:folder_information(root,[c.folder for c in self.cases]))
        menus.add_command(label='Window size',command=self.window_settings)
        menus.add_command(label='Reorder cases…',command=self.reorder_cases)
        # Three distinct control rows; no overflowing horizontal pack that covers plots.
        top=ttk.Frame(root,padding=(8,5));top.pack(side='top',fill='x')
        ttk.Label(top,text='Field').grid(row=0,column=0,sticky='w',padx=3)
        ttk.Combobox(top,textvariable=self.field,values=list(FIELD_NAMES),state='readonly',width=16).grid(row=0,column=1,padx=3)
        ttk.Checkbutton(top,text='Streamfunction contours',variable=self.psi,command=self.draw).grid(row=0,column=2,padx=8)
        ttk.Label(top,text='Δψ/(U∞D)').grid(row=0,column=3)
        self.spacing_entry=ttk.Entry(top,textvariable=self.spacing,width=7);self.spacing_entry.grid(row=0,column=4,padx=4)
        self.spacing_entry.bind('<Return>',lambda e:self.draw())
        ttk.Checkbutton(top,text='Near-zero levels',variable=self.near,command=self.draw).grid(row=0,column=5,padx=6)
        ttk.Label(top,text='ω source').grid(row=0,column=6,padx=3)
        ttk.Combobox(top,textvariable=self.source,values=['velocity','solver'],state='readonly',width=10).grid(row=0,column=7,padx=3)
        ttk.Checkbutton(top,text='Cylinder',variable=self.show_wall,command=self.draw).grid(row=0,column=8,padx=7)
        ttk.Label(top,text='Layout').grid(row=0,column=9,padx=4)
        ttk.Combobox(top,textvariable=self.layout,values=['Auto','Column','Row','Grid'],state='readonly',width=9).grid(row=0,column=10,padx=3)
        ttk.Button(top,text='Folder key',command=lambda:folder_information(root,[c.folder for c in self.cases])).grid(row=0,column=11,padx=5)
        nav=ttk.Frame(root,padding=(8,5));nav.pack(side='top',fill='x')
        for name,callback in [('|<',lambda:self.set_frame(0)),('<',lambda:self.set_frame(self.i-1))]:
            ttk.Button(nav,text=name,command=callback,width=4).pack(side='left')
        self.playbtn=ttk.Button(nav,text='Play',command=self.toggle,width=7);self.playbtn.pack(side='left',padx=5)
        for name,callback in [('>',lambda:self.set_frame(self.i+1)),('>|',lambda:self.set_frame(len(self.times)-1))]:
            ttk.Button(nav,text=name,command=callback,width=4).pack(side='left')
        self.slider=tk.Scale(nav,from_=0,to=len(self.times)-1,orient='horizontal',showvalue=False,
                             command=lambda x:self.set_frame(int(float(x)),from_slider=True))
        self.slider.pack(side='left',fill='x',expand=True,padx=9)
        ttk.Label(nav,text='FPS').pack(side='left');ttk.Entry(nav,textvariable=self.fps,width=5).pack(side='left',padx=4)
        ttk.Label(nav,text='Frame step').pack(side='left',padx=(8,2))
        ttk.Combobox(nav,textvariable=self.play_stride,values=['1','2','4','8','16'],width=4,state='readonly').pack(side='left')
        ttk.Checkbutton(nav,text='Contours while playing',variable=self.show_contours_play).pack(side='left',padx=7)
        ttk.Button(nav,text='Save MP4',command=self.save_mp4).pack(side='left',padx=5)
        limbar=ttk.Frame(root,padding=(8,5));limbar.pack(side='top',fill='x')
        for tag,var in [('x min',self.xmin),('x max',self.xmax),('y min',self.ymin),('y max',self.ymax),('Colour min',self.cmin),('Colour max',self.cmax)]:
            ttk.Label(limbar,text=tag).pack(side='left',padx=(7,2))
            entry=ttk.Entry(limbar,textvariable=var,width=8);entry.pack(side='left')
            entry.bind('<Return>',lambda e:self.draw())
        ttk.Button(limbar,text='Apply settings',command=self.draw).pack(side='left',padx=8)
        ttk.Button(limbar,text='Window size',command=self.window_settings).pack(side='left')
        ttk.Button(limbar,text='Reorder Cases',command=self.reorder_cases).pack(side='left',padx=6)
        ttk.Button(limbar,text='Change Folders',command=self.change_folders).pack(side='left',padx=6)
        ttk.Button(limbar,text='Open New Viewer',command=self.open_new_viewer).pack(side='left',padx=6)
        ttk.Button(limbar,text='Save PNG',command=self.save_png).pack(side='right')
        self.status=ttk.Label(root,text='Loading case geometry…',padding=(10,3))
        self.status.pack(side='bottom',fill='x')
        # Plot tabs: flow field and one radial-profile panel per selected folder.
        self.tabs=ttk.Notebook(root)
        self.tabs.pack(side='top',fill='both',expand=True)
        self.flow_tab=ttk.Frame(self.tabs)
        self.radial_tab=ttk.Frame(self.tabs)
        self.tabs.add(self.flow_tab,text='Flow Field')
        self.tabs.add(self.radial_tab,text='Radial Profiles')
        self.tabs.bind('<<NotebookTabChanged>>',self._on_tab_changed)
        # Scrollable plotting region: multiple stacked panels never superimpose.
        body=ttk.Frame(self.flow_tab);body.pack(side='top',fill='both',expand=True)
        self.scroll=tk.Canvas(body,highlightthickness=0)
        scrollbar=ttk.Scrollbar(body,orient='vertical',command=self.scroll.yview)
        self.scroll.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side='right',fill='y');self.scroll.pack(side='left',fill='both',expand=True)
        self.plot_holder=ttk.Frame(self.scroll)
        self.plot_win=self.scroll.create_window((0,0),window=self.plot_holder,anchor='nw')
        self.plot_holder.bind('<Configure>',lambda e:self.scroll.configure(scrollregion=self.scroll.bbox('all')))
        self.scroll.bind('<Configure>',self._resize_scroll)
        self.fig=Figure(figsize=(12,7),dpi=100)
        self.canvas=FigureCanvasTkAgg(self.fig,master=self.plot_holder)
        self.canvas.get_tk_widget().pack(side='top',fill='both',expand=True)
        toolbar=NavigationToolbar2Tk(self.canvas,self.plot_holder,pack_toolbar=False)
        toolbar.update();toolbar.pack(side='bottom',fill='x')
        # The Radial Profiles tab is independent of the flow-field canvas.
        # This avoids rebuilding expensive streamline contours when only the
        # requested radial profile is changed.
        radial_bar=ttk.Frame(self.radial_tab,padding=(9,7))
        radial_bar.pack(side='top',fill='x')
        ttk.Label(radial_bar,text='Parameter').pack(side='left',padx=(0,4))
        self.radial_field_box=ttk.Combobox(
            radial_bar,textvariable=self.radial_field,
            values=list(FIELD_NAMES),state='readonly',width=15)
        self.radial_field_box.pack(side='left',padx=(0,12))
        ttk.Label(radial_bar,text='θ (°)').pack(side='left')
        self.radial_angle_entry=ttk.Entry(radial_bar,textvariable=self.radial_angle,width=8)
        self.radial_angle_entry.pack(side='left',padx=(5,12))
        self.radial_angle_entry.bind('<Return>',lambda _e:self._draw_radial())
        ttk.Checkbutton(radial_bar,text='Potential-flow reference (free-slip only)',
                        variable=self.radial_show_exact,
                        command=self._draw_radial).pack(side='left',padx=(0,12))
        ttk.Button(radial_bar,text='Update profiles',command=self._draw_radial).pack(side='left',padx=4)
        radial_limits=ttk.Frame(self.radial_tab,padding=(9,3))
        radial_limits.pack(side='top',fill='x')
        for caption,var in [('x min',self.radial_xmin),('x max',self.radial_xmax),
                            ('y min',self.radial_ymin),('y max',self.radial_ymax)]:
            ttk.Label(radial_limits,text=caption).pack(side='left',padx=(6,2))
            entry=ttk.Entry(radial_limits,textvariable=var,width=9)
            entry.pack(side='left',padx=(0,5))
            entry.bind('<Return>',lambda _e:self._draw_radial())
        ttk.Button(radial_limits,text='Apply limits',command=self._draw_radial).pack(side='left',padx=4)
        ttk.Button(radial_limits,text='Auto / Reset',command=self._reset_radial_limits).pack(side='left',padx=4)
        ttk.Button(radial_limits,text='Save radial PNG',command=self._save_radial_png).pack(side='right',padx=5)

        radial_body=ttk.Frame(self.radial_tab)
        radial_body.pack(side='top',fill='both',expand=True)
        self.radial_scroll=tk.Canvas(radial_body,highlightthickness=0)
        radial_scrollbar=ttk.Scrollbar(radial_body,orient='vertical',command=self.radial_scroll.yview)
        self.radial_scroll.configure(yscrollcommand=radial_scrollbar.set)
        radial_scrollbar.pack(side='right',fill='y')
        self.radial_scroll.pack(side='left',fill='both',expand=True)
        self.radial_holder=ttk.Frame(self.radial_scroll)
        self.radial_window=self.radial_scroll.create_window((0,0),window=self.radial_holder,anchor='nw')
        self.radial_holder.bind('<Configure>',lambda _e:self.radial_scroll.configure(
            scrollregion=self.radial_scroll.bbox('all')))
        self.radial_scroll.bind('<Configure>',self._resize_radial_scroll)
        self.radial_fig=Figure(figsize=(11,7),dpi=100)
        self.radial_canvas=FigureCanvasTkAgg(self.radial_fig,master=self.radial_holder)
        self.radial_canvas.get_tk_widget().pack(side='top',fill='both',expand=True)
        radial_toolbar=NavigationToolbar2Tk(self.radial_canvas,self.radial_holder,pack_toolbar=False)
        radial_toolbar.update()
        radial_toolbar.pack(side='bottom',fill='x')
        self.radial_field.trace_add('write',lambda *_:self._draw_radial_if_active())
        self.field.trace_add('write',lambda *_:self.draw())
        self.layout.trace_add('write',lambda *_:self.draw())
        self.source.trace_add('write',lambda *_:self.draw())
        self.root.protocol('WM_DELETE_WINDOW',self.close)
        self.draw()

    def _on_tab_changed(self,_event=None):
        if self.tabs.select()==str(self.radial_tab):
            self._draw_radial()
        else:
            self.draw()

    def _draw_radial_if_active(self):
        if hasattr(self,'radial_tab') and self.tabs.select()==str(self.radial_tab):
            self._draw_radial()

    def _reset_radial_limits(self):
        for var in (self.radial_xmin,self.radial_xmax,self.radial_ymin,self.radial_ymax):
            var.set('')
        self._draw_radial()

    def _resize_radial_scroll(self,event):
        self.radial_scroll.itemconfigure(self.radial_window,width=max(100,event.width))
        self._resize_radial_fig()

    def _resize_radial_fig(self):
        if not hasattr(self,'radial_fig'):return
        width=max(760,self.radial_scroll.winfo_width()-20)
        # Every result folder receives an independent plot, vertically stacked.
        height=max(300,len(self.cases)*330+45)
        self.radial_fig.set_size_inches(width/self.radial_fig.dpi,height/self.radial_fig.dpi,forward=False)
        self.radial_canvas.get_tk_widget().configure(width=width,height=height)
        self.radial_scroll.configure(scrollregion=self.radial_scroll.bbox('all'))

    @staticmethod
    def _interpolate_reference_profile(case,field,angle_deg):
        """Match the single viewer: interpolate analytical rings at the same θ."""
        theta=np.mod(np.deg2rad(float(angle_deg)),2*np.pi)
        k=int(np.searchsorted(case.theta,theta))
        left=(k-1)%case.nt
        right=k%case.nt
        a0=float(case.theta[left]);a1=float(case.theta[right])
        if right==0:a1+=2*np.pi
        if theta<a0:theta+=2*np.pi
        weight=(theta-a0)/(a1-a0)
        values=case.polar(case.reference_values(field))
        return (1-weight)*values[left,:]+weight*values[right,:]

    def _draw_radial(self):
        if not hasattr(self,'radial_canvas') or self._drawing:return
        self._drawing=True
        try:
            field=self.radial_field.get()
            angle=float(self.radial_angle.get())
            if not np.isfinite(angle):raise ValueError('Angle must be finite.')
            boundaries=[]
            for a,b in ((self.radial_xmin,self.radial_xmax),
                        (self.radial_ymin,self.radial_ymax)):
                low=a.get().strip();high=b.get().strip()
                if bool(low)!=bool(high):
                    raise ValueError('Enter both limits for each axis, or leave both blank.')
                if low:
                    bounds=(float(low),float(high))
                    if not np.all(np.isfinite(bounds)) or bounds[0]>=bounds[1]:
                        raise ValueError('Axis limits must be finite and increasing.')
                else:bounds=None
                boundaries.append(bounds)
            xlim,ylim=boundaries
            n=len(self.cases)
            if len(self._radial_axes)!=n:
                self.radial_fig.clear()
                self._radial_axes=self.radial_fig.subplots(n,1,squeeze=False).ravel().tolist()
                self.radial_fig.subplots_adjust(left=.11,right=.96,top=.96,bottom=.08,
                                                hspace=.55 if n>1 else .25)
                self._resize_radial_fig()
            target_time=self.times[self.i]
            for j,(case,ax) in enumerate(zip(self.cases,self._radial_axes)):
                frame=case.nearest(target_time)
                x=case.radii-case.wall_r  # (r-r_0)/D
                y=radial_profile(case,frame,field,angle)
                ax.clear()
                ax.plot(x,y,color='black',lw=1.35,label='SPH')
                if self.radial_show_exact.get() and case.has_potential_reference:
                    exact=self._interpolate_reference_profile(case,field,angle)
                    ax.plot(x,exact,ls='--',color='tab:red',lw=1.15,
                            label='Potential flow')
                    ax.legend(frameon=False,fontsize=8,loc='best')
                ax.set(xlabel=r'$(r-r_0)/D$',ylabel=FIELD_NAMES[field])
                folder_label=case.folder.name
                if len(folder_label)>36:folder_label=folder_label[:33]+'...'
                ax.set_title(f'Case {j+1}: {folder_label}  |  ' + fr'$Re={case.Re:g}$ | '
                             fr'$t={case.times[frame]:.4g}\,\mathrm{{s}}$ | '
                             fr'$\theta={angle:g}^\circ$',fontsize=10,pad=8)
                ax.grid(True,alpha=.16,lw=.55)
                journal_axes(ax,grid=True)
                if xlim:ax.set_xlim(xlim)
                if ylim:ax.set_ylim(ylim)
            self.radial_canvas.draw_idle()
        except Exception as exc:
            if not self.playing and not self.exporting:
                messagebox.showerror('Radial profile error',f'{type(exc).__name__}: {exc}',parent=self.root)
            else:print(f'[EWCSPH] Radial profile error: {exc}',flush=True)
        finally:self._drawing=False

    def _save_radial_png(self):
        filename=filedialog.asksaveasfilename(parent=self.root,
            title='Save radial-profile comparison',defaultextension='.png',
            filetypes=[('PNG image','*.png')])
        if filename:
            self._draw_radial()
            self.radial_fig.savefig(filename,dpi=200)

    def _resize_scroll(self,event):
        self.scroll.itemconfigure(self.plot_win,width=max(100,event.width))
        self._update_figure_size()

    def _update_figure_size(self):
        if not self._shape:return
        rows,cols=self._shape
        w=max(760,self.scroll.winfo_width()-20)
        h=max(self.scroll.winfo_height()-20,rows*280+60)
        self.fig.set_size_inches(w/self.fig.dpi,h/self.fig.dpi,forward=False)
        self.canvas.get_tk_widget().configure(width=w,height=h)
        self.scroll.configure(scrollregion=self.scroll.bbox('all'))

    def _choose_folders(self):
        dialog=MultiFolderDialog(self.root)
        folders=list(dialog.result or [])
        if not folders:return []
        arranged=reorder_case_folders(self.root,folders)
        return arranged if arranged is not None else []

    def reorder_cases(self):
        """Reorder live case panels and radial profiles without reloading CSVs."""
        if self.exporting:return
        arranged=reorder_case_folders(self.root,[str(c.folder) for c in self.cases],
                                      title='Reorder loaded EWCSPH cases')
        if arranged is None:return
        by_folder={str(c.folder):c for c in self.cases}
        self.cases=[by_folder[folder] for folder in arranged]
        # Rebuild only figure artists: each Case retains its file and psi caches.
        self.fig.clear()
        self._shape=None
        self._axes=[]
        self._cax=None
        self._bar=None
        self.radial_fig.clear()
        self._radial_axes=[]
        if self.tabs.select()==str(self.radial_tab):
            self._draw_radial()
        else:
            self.draw()

    @staticmethod
    def _check_folders(folders):
        cases=[AvailableFramesCase(str(p)) for p in folders]
        if not cases:raise ValueError('Select at least one EWCSPH result folder')
        if max(c.times[0] for c in cases)>min(c.times[-1] for c in cases):
            raise ValueError('Selected result folders have no common simulation time interval')
        return cases

    def _stop_for_reload(self):
        self.playing=False
        if self.after_id is not None:
            self.root.after_cancel(self.after_id);self.after_id=None

    def change_folders(self):
        """Reload datasets in-place while preserving the window dimensions."""
        if self.exporting:return
        folders=self._choose_folders()
        if not folders:return
        try:self._check_folders(folders)
        except Exception as exc:
            messagebox.showerror('Invalid comparison folders',str(exc),parent=self.root);return
        old_size=self.root.geometry()
        self._stop_for_reload()
        for child in list(self.root.winfo_children()):child.destroy()
        self.root.configure(menu='')
        self.__init__(self.root,folders)
        self.root.geometry(old_size)
        print('[EWCSPH] Comparison folders changed:',folders,flush=True)

    def open_new_viewer(self):
        """Open a wholly independent comparison process."""
        folders=self._choose_folders()
        if not folders:return
        try:self._check_folders(folders)
        except Exception as exc:
            messagebox.showerror('Invalid comparison folders',str(exc),parent=self.root);return
        try:launch_viewer(__file__,folders)
        except Exception as exc:messagebox.showerror('Could not open new viewer',str(exc),parent=self.root)

    def window_settings(self):
        dlg=tk.Toplevel(self.root);dlg.title('Comparison window size');dlg.transient(self.root)
        for i,(name,var) in enumerate([('Width (pixels)',self.window_width),('Height (pixels)',self.window_height)]):
            ttk.Label(dlg,text=name).grid(row=i,column=0,padx=10,pady=7)
            ttk.Entry(dlg,textvariable=var,width=9).grid(row=i,column=1,padx=10,pady=7)
        def apply():
            try:
                w,h=int(self.window_width.get()),int(self.window_height.get())
                if w<850 or h<500:raise ValueError('Minimum 850 × 500 pixels')
                self.root.geometry(f'{w}x{h}');dlg.destroy()
            except ValueError as exc:messagebox.showerror('Invalid window size',str(exc),parent=dlg)
        ttk.Button(dlg,text='Apply',command=apply).grid(row=2,column=0,columnspan=2,pady=10)

    def set_frame(self,i,from_slider=False):
        j=int(np.clip(i,0,len(self.times)-1))
        if from_slider and j==self.i:return
        self.i=j
        if not from_slider:
            self._suspend_slider=True;self.slider.set(self.i);self._suspend_slider=False
        if not self._suspend_slider:self.draw()
    def toggle(self):
        self.playing=not self.playing
        self.playbtn.config(text='Pause' if self.playing else 'Play')
        if self.playing:self.step()
        elif self.after_id is not None:
            self.root.after_cancel(self.after_id);self.after_id=None;self.draw()
    def step(self):
        if not self.playing:return
        if self.i>=len(self.times)-1:
            self.playing=False;self.playbtn.config(text='Play');self.draw();return
        self.set_frame(self.i+max(1,int(self.play_stride.get())))
        try:delay=max(30,int(1000/float(self.fps.get())))
        except ValueError:delay=100
        self.after_id=self.root.after(delay,self.step)
    def close(self):
        self.playing=False
        if self.after_id is not None:self.root.after_cancel(self.after_id)
        self.root.destroy()
    def draw(self):
        if not hasattr(self,'canvas') or self._drawing:return
        if hasattr(self,'tabs') and self.tabs.select()==str(self.radial_tab):
            self._draw_radial()
            return
        self._drawing=True
        t=self.times[self.i];field=self.field.get();n=len(self.cases)
        self.status.config(text=f'Time {t:.4g} s | {self.i+1}/{len(self.times)} | {n} cases')
        try:
            if field not in self.limits:
                all_lims=[c.initial_stats(field) for c in self.cases]
                self.limits[field]=(min(x[0] for x in all_lims),max(x[1] for x in all_lims))
                if field=='vorticity':
                    maximum=max(abs(x) for x in self.limits[field]);self.limits[field]=(-maximum,maximum)
            lim=self.limits[field]
            cmin=self.cmin.get().strip();cmax=self.cmax.get().strip()
            if cmin and cmax:
                lim=(float(cmin),float(cmax))
                if not np.isfinite(lim).all() or lim[0]>=lim[1]:raise ValueError('Colour limits must be increasing finite numbers')
            elif cmin or cmax:raise ValueError('Supply both colour limits, or leave both empty for automatic scaling')
            step=float(self.spacing.get())
            if not np.isfinite(step) or step<=0:raise ValueError('Contour spacing must be greater than zero')
            xv=(float(self.xmin.get()),float(self.xmax.get()))
            yv=(float(self.ymin.get()),float(self.ymax.get()))
            if xv[0]>=xv[1] or yv[0]>=yv[1]:raise ValueError('Invalid view limits')
            layout=self.layout.get();asp=(xv[1]-xv[0])/(yv[1]-yv[0])
            if layout=='Row' or (layout=='Auto' and asp<.77):nr,nc=1,n
            elif layout=='Grid' or (layout=='Auto' and .77<=asp<=1.3):nc=int(np.ceil(np.sqrt(n)));nr=int(np.ceil(n/nc))
            else:nr,nc=n,1
            shape=(nr,nc)
            if shape!=self._shape:
                self.fig.clear()
                gs=self.fig.add_gridspec(nr,nc,left=.095,right=.89,top=.945,bottom=.075,hspace=.45,wspace=.24)
                axes=np.array([[self.fig.add_subplot(gs[r,c]) for c in range(nc)] for r in range(nr)],dtype=object)
                self._axes=axes;self._shape=shape
                self._cax=self.fig.add_axes([.92,.22,.018,.57]);self._bar=None
                self._update_figure_size()
            else:axes=self._axes
            for j,c in enumerate(self.cases):
                ax=axes[j//nc,j%nc];ii=c.nearest(t)
                draw_field(ax,c,ii,field,self.psi.get(),step,self.near.get(),self.source.get(),lim,self.show_wall.get(),
                           update_contours=(not self.playing or self.show_contours_play.get()))
                ax.set_xlim(xv);ax.set_ylim(yv)
                ax.set_title(fr'Case {j+1}: $Re={c.Re:g}$   |   $t={c.times[ii]:.4g}\,\mathrm{{s}}$   |   $h/\Delta p={c.hdp:g}$',fontsize=9,pad=8)
                ax.set_aspect('equal',adjustable='box');journal_axes(ax)
            for j in range(n,nr*nc):axes[j//nc,j%nc].set_visible(False)
            cmap='RdBu_r' if field=='vorticity' else 'turbo'
            if self._bar is None:
                self._sm=ScalarMappable(norm=Normalize(*lim),cmap=cmap)
                self._bar=self.fig.colorbar(self._sm,cax=self._cax,label=FIELD_NAMES[field])
            else:
                self._sm.set_norm(Normalize(*lim));self._sm.set_cmap(cmap)
                self._bar.update_normal(self._sm);self._bar.set_label(FIELD_NAMES[field])
            self.canvas.draw_idle()
        except Exception as e:
            if not self.playing and not self.exporting:messagebox.showerror('Plot error',f'{type(e).__name__}: {e}',parent=self.root)
            else:print(f'[EWCSPH] Plot error: {type(e).__name__}: {e}')
        finally:self._drawing=False
    def save_png(self):
        filename=filedialog.asksaveasfilename(parent=self.root,title='Export comparison figure',defaultextension='.png',filetypes=[('PNG','*.png')])
        if filename:
            if self.tabs.select()==str(self.radial_tab):
                self._draw_radial()
                self.radial_fig.savefig(filename,dpi=180)
            else:self.fig.savefig(filename,dpi=180)
    def save_mp4(self):
        filename=filedialog.asksaveasfilename(parent=self.root,title='Save comparison animation',defaultextension='.mp4',filetypes=[('MP4','*.mp4')])
        if not filename or self.exporting:return
        self.exporting=True;previous=self.i;self.playing=False
        previous_tab=self.tabs.select()
        self.tabs.select(self.flow_tab)
        if self.after_id is not None:self.root.after_cancel(self.after_id);self.after_id=None
        dialog=tk.Toplevel(self.root);dialog.title('Exporting comparison');dialog.transient(self.root)
        progress=ttk.Label(dialog,text='Preparing MP4…');progress.pack(padx=28,pady=20)
        dialog.update()
        try:
            fps=max(1,min(60,int(float(self.fps.get()))))
            with imageio.get_writer(filename,format='FFMPEG',fps=fps,codec='libx264',quality=8,macro_block_size=2) as writer:
                for idx in range(len(self.times)):
                    self.i=idx;self.draw();self.canvas.draw()
                    rgb=np.ascontiguousarray(np.asarray(self.canvas.buffer_rgba())[:,:,:3])
                    writer.append_data(rgb)
                    if idx%10==0:
                        progress.config(text=f'Writing frame {idx+1}/{len(self.times)}')
                        dialog.update()
            messagebox.showinfo('MP4 saved',filename,parent=self.root)
        except Exception as e:messagebox.showerror('MP4 export failed',str(e),parent=self.root)
        finally:
            self.exporting=False;self.i=previous;self.playing=False;self.playbtn.config(text='Play')
            if dialog.winfo_exists():dialog.destroy()
            self.set_frame(previous);self.draw()
            self.tabs.select(previous_tab)

def main():
    """Robust startup: make folder chooser visible and report errors."""
    import sys
    import traceback
    from tkinter import messagebox
    parser = argparse.ArgumentParser()
    parser.add_argument("folders", nargs="*")
    args, _ = parser.parse_known_args()
    print("[EWCSPH] Starting viewer...", flush=True)
    root = None
    try:
        root = tk.Tk()
        root.title("EWCSPH - Choose simulation results")
        root.geometry("540x100")
        root.lift()
        root.attributes("-topmost", True)
        root.update()
        root.after(500, lambda: root.attributes("-topmost", False) if root.winfo_exists() else None)
        if args.folders:
            folders = args.folders
        else:
            print("[EWCSPH] Opening multi-folder picker. Check Alt+Tab if necessary.", flush=True)
            dialog = MultiFolderDialog(root)
            folders = dialog.result
        if not folders:
            print("[EWCSPH] No folders selected; viewer closed.", flush=True)
            root.destroy()
            return
        arranged=reorder_case_folders(root,folders)
        if arranged is None:
            print('[EWCSPH] Case ordering cancelled.',flush=True)
            root.destroy()
            return
        folders=arranged
        print("[EWCSPH] Loading folders: " + ", ".join(map(str, folders)), flush=True)
        root.deiconify()
        CompareViewer(root, folders)
        root.lift()
        root.mainloop()
    except Exception:
        details = traceback.format_exc()
        print("[EWCSPH] STARTUP ERROR:\n" + details, file=sys.stderr, flush=True)
        try:
            if root is not None and root.winfo_exists():
                root.deiconify()
                messagebox.showerror("EWCSPH startup error", details[-4500:], parent=root)
                root.destroy()
        except Exception:
            pass
        raise

if __name__ == "__main__":
    main()

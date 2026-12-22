#!/usr/bin/env python3
"""Kursstufe, 3.10: RLC-Reihenschaltung und Resonanz.
Python 3, NumPy, Matplotlib, Tkinter. --test: Modell- und Renderingtests.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; ORANGE="#b97536"
INK="#253946"; GREY="#7a8791"; PURPLE="#805ca4"
DEFAULT=dict(U=6.,f=200.,R=30.,C=5.,L=44.,N=2.,t=0.)
PARAMS=[
 ("U","Û","V","Scheitelspannung",0.,24.,.1,2),
 ("f","f","Hz","Frequenz",10.,2000.,1.,1),
 ("R","R","Ω","Gesamter ohmscher Widerstand",5.,300.,1.,1),
 ("C","C","µF","Kapazität",1.,100.,1.,1),
 ("L","L","mH","Induktivität",10.,500.,1.,1),
 ("N","N","","Anzahl der Perioden",1.,4.,1.,0)]
def num(x,d=2):
    if abs(x)<1e-10:return "0"
    digits=max(d,min(8,2-int(math.floor(math.log10(abs(x))))))
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".",",") if digits else f"{x:.0f}"
def fmt(x,d):return f"{x:.{d}f}".replace(".",",")
def resonance(p):return 1/(2*math.pi*math.sqrt(p["L"]*1e-3*p["C"]*1e-6))
def frequency_model(p,f):
    w=2*np.pi*np.asarray(f,dtype=float);xl=w*p["L"]*1e-3;xc=1/(w*p["C"]*1e-6)
    x=xl-xc;z=np.hypot(p["R"],x);phi=np.arctan2(x,p["R"]);ihat=p["U"]/z
    return dict(xl=xl,xc=xc,x=x,Z=z,phi=phi,ihat=ihat)
def model(p,t):
    m=frequency_model(p,p["f"]);w=2*math.pi*p["f"];a=w*np.asarray(t,dtype=float);b=a-m["phi"]
    ur=m["ihat"]*p["R"];ul=m["ihat"]*m["xl"];uc=m["ihat"]*m["xc"]
    m.update(omega=w,T=1/p["f"],f0=resonance(p),U=p["U"]*np.sin(a),I=m["ihat"]*np.sin(b),
             ur=ur,ul=ul,uc=uc,UR=ur*np.sin(b),UL=ul*np.cos(b),UC=-uc*np.cos(b))
    return m
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=7)
def line(ax,a,b,c=INK,lw=2,**kw):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=INK,lw=2,**kw):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,color=c,lw=lw,**kw))
def circuit(ax,p,m):
    title(ax,"RLC-Reihenschaltung");ax.set(xlim=(0,8),ylim=(0,3.8),aspect="equal");ax.axis("off")
    l,r,b,t=.65,7.35,.72,2.52;s=4.
    line(ax,(l,t),(l,b));line(ax,(r,t),(r,b))
    # AC source in bottom branch, conventional sinusoidal source symbol.
    line(ax,(l,b),(s-.42,b));line(ax,(s+.42,b),(r,b))
    ax.add_patch(Circle((s,b),.42,ec=INK,fc="white",lw=1.8))
    q=np.linspace(-np.pi,np.pi,80);ax.plot(s+q*.087,b+.14*np.sin(q),c=BLUE,lw=1.6)
    ax.text(s+.57,b-.29,r"$U(t)$",color=BLUE,fontsize=10,va="center")
    # Positive current flows clockwise (source voltage orientation chosen consistently).
    rr,cc,ll=2.05,4.,5.95
    line(ax,(l,t),(rr-.52,t));ax.add_patch(Rectangle((rr-.52,t-.18),1.04,.36,ec=INK,fc="white",lw=1.8))
    line(ax,(rr+.52,t),(cc-.13,t));line(ax,(cc-.13,t-.45),(cc-.13,t+.45),lw=2.2);line(ax,(cc+.13,t-.45),(cc+.13,t+.45),lw=2.2)
    line(ax,(cc+.13,t),(ll-.64,t))
    for j in range(4):
        q=np.linspace(0,np.pi,40);ax.plot(ll-.64+(j+q/np.pi)*.32,t+.25*np.sin(q),c=INK,lw=1.8)
    line(ax,(ll+.64,t),(r,t))
    for x,label,col in [(rr,r"$R$ = "+num(p["R"])+" Ω",GREEN),(cc,r"$C$ = "+num(p["C"])+" µF",ORANGE),(ll,r"$L$ = "+num(p["L"])+" mH",PURPLE)]:
        ax.text(x,t+.65,label,ha="center",va="bottom",fontsize=9.5,color=col)
    if abs(float(m["I"]))>1e-10:
        y1,y2=(1.16,1.98) if m["I"]>0 else (1.98,1.16)
        arrow(ax,(l,y1),(l,y2),RED,lw=2.5)
    ax.text(l+.27,1.57,r"$I(t)$",color=RED,fontsize=10,va="center")
def phasors(ax,p,m):
    title(ax,"Spannungszeiger")
    # All voltage phasors share one scale; current is the horizontal reference.
    ur,ul,uc=m["ur"],m["ul"],m["uc"];dy=ul-uc
    scale=max(ur,ul,uc,p["U"],.01)
    # Normalize only the drawing coordinates, maintaining voltage ratios.
    ur,ul,uc,dy=[x/scale for x in (ur,ul,uc,dy)]
    ax.set(xlim=(-.48,1.55),ylim=(-1.17,1.17),aspect="equal");ax.axis("off")
    line(ax,(-.16,0),(1.4,0),GREY,.8,ls=":")
    line(ax,(0,-1.08),(0,1.08),GREY,.8,ls=":")
    if p["U"]>0:
        arrow(ax,(0,0),(ur,dy),BLUE,3.2,zorder=3)
        arrow(ax,(0,0),(ur,0),GREEN,1.8,zorder=4)
        arrow(ax,(0,0),(0,ul),PURPLE,2.4,zorder=4)
        arrow(ax,(0,0),(0,-uc),ORANGE,2.4,zorder=4)
        line(ax,(ur,0),(ur,dy),GREY,1.2,ls="--")
        line(ax,(0,dy),(ur,dy),GREY,.8,ls=":")
        if abs(m["phi"])>.05:
            a=np.linspace(0,m["phi"],40);rad=min(.28,max(.09,.4*math.hypot(ur,dy)))
            ax.plot(rad*np.cos(a),rad*np.sin(a),color=RED,lw=1.3)
            h=m["phi"]/2;ax.text((rad+.09)*np.cos(h),(rad+.09)*np.sin(h),r"$\varphi$",color=RED,fontsize=10,ha="center",va="center")
    ax.text(1.43,.04,r"$I$-Richtung",color=RED,ha="right",va="bottom",fontsize=9)
    # Key avoids overlap even when capacitive and inductive voltages cancel.
    for x,lab,col in [(.02,r"$\hat U$",BLUE),(.27,r"$\hat U_\mathrm{R}$",GREEN),(.52,r"$\hat U_\mathrm{L}$",PURPLE),(.77,r"$\hat U_\mathrm{C}$",ORANGE)]:
        ax.text(x,-.045,lab,transform=ax.transAxes,color=col,ha="left",va="top",fontsize=11)
def rows(ax,p,m,show):
    title(ax,"Messwerte");ax.axis("off")
    vals=[(r"$U(t)$",num(float(m["U"]))+" V",BLUE),(r"$I(t)$",num(float(m["I"])*1000)+" mA",RED),
          (r"$\hat I$",num(m["ihat"]*1000)+" mA",RED),
          (r"$\hat U_\mathrm{R}$",num(m["ur"])+" V",GREEN),(r"$\hat U_\mathrm{L}$",num(m["ul"])+" V",PURPLE),(r"$\hat U_\mathrm{C}$",num(m["uc"])+" V",ORANGE),
          (r"$X_\mathrm{L}-X_\mathrm{C}$",num(m["x"])+" Ω",INK),(r"$Z$",num(m["Z"])+" Ω",INK),
          (r"$\varphi$",num(math.degrees(m["phi"]))+"°",RED)]
    if show:vals.append((r"$f_0$",num(m["f0"])+" Hz",BLUE))
    step=.078 if show else .097
    for n,(label,value,c) in enumerate(vals):
        y=.97-n*step;ax.text(.01,y,label,color=c,fontsize=10,va="center");ax.text(.99,y,value,color=c,fontsize=10,ha="right",va="center")
        ax.axhline(y-step/2,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
    if show:
        ax.text(.01,.12,r"$Z=\sqrt{R^2+(X_\mathrm{L}-X_\mathrm{C})^2}$",fontsize=11,color=INK,va="center")
        ax.text(.01,.005,r"$f_0=\dfrac{1}{2\pi\,\sqrt{L\,C}}$",fontsize=11,color=BLUE,va="center")
    else:
        ax.text(.01,.065,"Vergleiche die Teilspannungen und die Stromstärke.",fontsize=9,color=GREY,va="center")
def axes_style(ax):
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(labelsize=9);ax.xaxis.set_major_locator(MaxNLocator(7));ax.yaxis.set_major_locator(MaxNLocator(5))
    form=FuncFormatter(lambda x,pos:num(x));ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form)
def timeplot(ax,p,m,parts):
    title(ax,"Spannung und Stromstärke")
    end=p["N"]/p["f"];t=p["t"];ts=np.linspace(0,t,max(2,int(700*t/end)+2));d=model(p,ts)
    ax2=ax.twinx();um=max(p["U"],.1,m["ur"] if parts else 0,m["ul"] if parts else 0,m["uc"] if parts else 0);im=max(m["ihat"]*1000,1.)
    ax.set(xlim=(0,end*1000),ylim=(-1.23*um,1.23*um),xlabel=r"$t$ / ms",ylabel=r"$U$ / V")
    ax2.set(ylim=(-1.85*im,1.85*im),ylabel=r"$I$ / mA")
    axes_style(ax);ax2.spines["top"].set_visible(False);ax2.yaxis.set_major_locator(MaxNLocator(5));ax2.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:num(x)))
    ax.yaxis.label.set_color(BLUE);ax2.yaxis.label.set_color(RED);ax.tick_params(axis="y",colors=BLUE);ax2.tick_params(axis="y",colors=RED,labelsize=9)
    a,=ax.plot(ts*1000,d["U"],c=BLUE,lw=2,label=r"$U(t)$")
    b,=ax2.plot(ts*1000,d["I"]*1000,c=RED,lw=2,ls="--",label=r"$I(t)$")
    handles=[a,b]
    if parts:
        for key,c,lab in [("UR",GREEN,r"$U_\mathrm{R}$"),("UL",PURPLE,r"$U_\mathrm{L}$"),("UC",ORANGE,r"$U_\mathrm{C}$")]:
            h,=ax.plot(ts*1000,d[key],c=c,lw=1.25,ls=":",label=lab);handles.append(h)
    ax.axvline(t*1000,color=GREY,ls=":",lw=1)
    ax.plot(t*1000,m["U"],"o",c=BLUE,ms=4);ax2.plot(t*1000,m["I"]*1000,"o",c=RED,ms=4)
    ax.legend(handles=handles,loc="upper right",fontsize=8,ncol=len(handles),framealpha=.95)
    return ax2
def freq_bounds(p,wide):
    if wide:return 10.,2000.
    f0=resonance(p)
    return max(10.,min(f0/3,p["f"]*.9)),min(2000.,max(f0*3,p["f"]*1.1))
def frequencyplots(zax,iax,p,m,show,wide):
    lo,hi=freq_bounds(p,wide);ff=np.unique(np.r_[np.linspace(lo,hi,1100),m["f0"],p["f"]]);ff=ff[(ff>=lo)&(ff<=hi)]
    d=frequency_model(p,ff)
    title(zax,"Wechselstromwiderstände");title(iax,"Resonanzkurve der Stromstärke")
    for a in (zax,iax):
        a.set(xlim=(lo,hi),xlabel=r"$f$ / Hz");axes_style(a)
        a.axvline(p["f"],color=GREY,ls=":",lw=1)
        if show:a.axvline(m["f0"],color=BLUE,ls="--",lw=1,alpha=.7)
    zax.set_ylabel(r"$Z, X$ / Ω")
    zax.plot(ff,d["xl"],c=PURPLE,lw=1.2,label=r"$X_\mathrm{L}$")
    zax.plot(ff,-d["xc"],c=ORANGE,lw=1.2,label=r"$-X_\mathrm{C}$")
    zax.plot(ff,d["x"],c=GREEN,lw=1.7,ls="--",label=r"$X_\mathrm{L}-X_\mathrm{C}$")
    zax.plot(ff,d["Z"],c=BLUE,lw=2,label=r"$Z$")
    zax.plot(p["f"],m["Z"],"o",c=BLUE,ms=5);zax.plot(p["f"],m["x"],"o",c=GREEN,ms=4)
    zax.legend(loc="upper center",fontsize=8,ncol=4,framealpha=.95)
    iax.set(ylabel=r"$\hat I$ / mA",ylim=(0,max(.1,p["U"]/p["R"]*1000*1.15)))
    iax.plot(ff,d["ihat"]*1000,c=RED,lw=2)
    iax.plot(p["f"],m["ihat"]*1000,"o",c=RED,ms=5)
    if show:
        iax.plot(m["f0"],p["U"]/p["R"]*1000,"o",c=BLUE,ms=5)
        iax.text(m["f0"],.98*iax.get_ylim()[1],r"$f_0$",color=BLUE,ha="center",va="top",fontsize=10)
def draw(fig,p,show=False,parts=False,wide=False):
    fig.clear();fig.set_facecolor("white");m=model(p,p["t"])
    gs=fig.add_gridspec(1,2,left=.035,right=.94,top=.93,bottom=.10,wspace=.31,width_ratios=[.85,1.35])
    lg=gs[0].subgridspec(3,1,height_ratios=[.75,1.0,1.38],hspace=.28)
    circuit(fig.add_subplot(lg[0]),p,m);phasors(fig.add_subplot(lg[1]),p,m);rows(fig.add_subplot(lg[2]),p,m,show)
    rg=gs[1].subgridspec(3,1,hspace=.59);a=fig.add_subplot(rg[0]);a2=timeplot(a,p,m,parts)
    z=fig.add_subplot(rg[1]);i=fig.add_subplot(rg[2]);frequencyplots(z,i,p,m,show,wide)
    fig.text(.035,.973,"Siebkette – RLC-Reihenschaltung",fontsize=12,color=INK,fontweight="bold")
    fig.text(.035,.015,"Stationärer Wechselstrom; ohmscher Gesamtwiderstand inklusive Wicklungswiderstand. Zeiger auf die Stromrichtung bezogen.",fontsize=9,color=GREY)
    return a,a2,z,i

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · RLC-Reihenschaltung und Resonanz");root.geometry("1450x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    header=ttk.Frame(root,padding=(14,6));header.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(header,text="RLC-Reihenschaltung und Resonanz",font=("Arial",19,"bold")).pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    bg=ttk.Style().lookup("TFrame","background") or "#f0f0f0"
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=bg);sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));wid=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(wid,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.8),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();show=tk.BooleanVar(value=False);parts=tk.BooleanVar(value=False);wide=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=();playing=False;last=0.;timer=None;updating=False;drag=False
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,show.get(),parts.get(),wide.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def end():return p["N"]/p["f"]
    def limits(k):return (0.,end()*1000) if k=="t" else next((d[4],d[5]) for d in PARAMS if d[0]==k)
    def digits(k):return 3 if k=="t" else next(d[7] for d in PARAMS if d[0]==k)
    def sync(keys):
        nonlocal updating
        updating=True
        for k in keys:
            scale,sv=controls[k];lo,hi=limits(k);scale.configure(from_=lo,to=hi);v=p[k]*1000 if k=="t" else p[k];scale.set(v);sv.set(fmt(v,digits(k)))
        updating=False
    def set_time(v):
        p["t"]=min(end(),max(0.,v));sync(("t",));schedule()
    def change(k,v,from_scale=False):
        if updating:return
        stop()
        if k=="t":set_time(v/1000);return
        d=next(x for x in PARAMS if x[0]==k);lo,hi=limits(k)
        if from_scale or k=="N":v=round(v/d[6])*d[6]
        v=min(hi,max(lo,v))
        if v!=p[k]:p[k]=v;p["t"]=0.
        sync((k,"t"));schedule()
    def section(s):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    def control(k,label,unit,desc):
        if desc:ttk.Label(panel,text=desc).pack(anchor="w")
        frame=ttk.Frame(panel);frame.pack(fill="x",pady=(1,3));top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[k]*1000 if k=="t" else p[k],digits(k)))
        ent=ttk.Entry(top,textvariable=sv,width=9,justify="right");ent.pack(side="right")
        lo,hi=limits(k);scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[k]=(scale,sv)
        scale.set(p[k]*1000 if k=="t" else p[k]);scale.configure(command=lambda x:change(k,float(x),True))
        def confirm(e=None):
            try:
                v=float(sv.get().strip().replace(",","."));assert math.isfinite(v)
            except (ValueError,AssertionError):sync((k,));return
            old=p[k]*1000 if k=="t" else p[k]
            if abs(old-v)>10**(-digits(k))/2:change(k,v)
            else:sync((k,))
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    def stop():
        nonlocal playing,timer
        playing=False
        if timer is not None:root.after_cancel(timer);timer=None
        play.configure(text="Start")
    def step():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();dt=min(.25,now-last);last=now
        set_time(p["t"]+dt*float(speed.get().replace(",","."))/(2*p["f"]))
        if p["t"]>=end():stop()
        else:timer=root.after(90,step)
    def toggle():
        nonlocal playing,last
        if playing:stop();return
        if p["t"]>=end():set_time(0.)
        playing=True;last=time.monotonic();play.configure(text="Pause");step()
    def reset_time():stop();set_time(0.)
    def reset():
        stop();p.update(DEFAULT);show.set(False);parts.set(False);wide.set(False);speed.set("1,0");sync(controls);schedule()
    section("Messung und Wiedergabe")
    buttons=ttk.Frame(panel);buttons.pack(fill="x")
    play=ttk.Button(buttons,text="Start",command=toggle);play.pack(side="left",fill="x",expand=True)
    ttk.Button(buttons,text="Anfang",command=reset_time).pack(side="left",fill="x",expand=True)
    control("t","t","ms","Zeit")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    section("Darstellung")
    ttk.Checkbutton(panel,text="Formeln und Resonanzfrequenz anzeigen",variable=show,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Teilspannungen im Zeitdiagramm",variable=parts,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Gesamter Frequenzbereich (10–2000 Hz)",variable=wide,command=schedule).pack(anchor="w")
    section("Versuchsparameter")
    for k,label,unit,desc,*_ in PARAMS:control(k,label,unit,desc)
    ttk.Button(panel,text="Resonanzfrequenz einstellen",command=lambda:change("f",resonance(p))).pack(fill="x",pady=(5,0))
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=8)
    def locate(e):
        if not axes or e.xdata is None:return
        if e.inaxes in axes[:2]:set_time(e.xdata/1000)
        elif e.inaxes in axes[2:]:change("f",e.xdata)
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in axes:stop();drag=True;locate(e)
    def motion(e):
        if drag and e.inaxes in axes[:2]:locate(e)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",motion);canvas.mpl_connect("button_release_event",release)
    root.protocol("WM_DELETE_WINDOW",lambda:(stop(),root.destroy()));refresh();root.mainloop()

class Tests(unittest.TestCase):
    def test_resonance(self):
        p=DEFAULT.copy();p["f"]=resonance(p);m=model(p,0)
        self.assertAlmostEqual(m["f0"],339.319478,places=3)
        self.assertAlmostEqual(m["x"],0);self.assertAlmostEqual(m["Z"],p["R"])
        self.assertAlmostEqual(m["ihat"],p["U"]/p["R"]);self.assertAlmostEqual(m["ul"],m["uc"]);self.assertAlmostEqual(m["phi"],0)
        for f in (p["f"]/2,p["f"]*2):
            z=frequency_model(p,f);self.assertLess(z["ihat"],m["ihat"])
    def test_phase_and_voltages(self):
        p=DEFAULT.copy()
        for f in (50,resonance(p),1500):
            p["f"]=f;t=np.linspace(0,1/f,301);m=model(p,t)
            np.testing.assert_allclose(m["UR"]+m["UL"]+m["UC"],m["U"],atol=1e-10)
            self.assertAlmostEqual(math.hypot(m["ur"],m["ul"]-m["uc"]),p["U"])
            self.assertAlmostEqual(m["phi"],math.atan2(m["x"],p["R"]))
            self.assertAlmostEqual(m["ihat"]*m["Z"],p["U"])
        self.assertLess(frequency_model(p,50)["phi"],0)
        self.assertGreater(frequency_model(p,1500)["phi"],0)
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,8),dpi=100);c=FigureCanvasAgg(fig)
        p=DEFAULT.copy()
        for f in (50,resonance(p),1500):
            p["f"]=f;p["t"]=1/f;draw(fig,p,True,True,False);c.draw()
        p["U"]=0;draw(fig,p,False,False,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:
        try:
            launch()
        except Exception:
            import traceback
            details=traceback.format_exc()
            print(details,file=sys.stderr)
            # Make startup errors visible after double-click on Windows.
            try:
                import tkinter as tk
                from tkinter import messagebox
                window=tk._default_root or tk.Tk()
                window.withdraw()
                messagebox.showerror("Simulation konnte nicht gestartet werden",details,parent=window)
                window.destroy()
            except Exception:
                pass
            sys.exit(1)


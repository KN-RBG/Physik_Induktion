#!/usr/bin/env python3
"""Magnetischer Fluss und allgemeines Induktionsgesetz – Kursstufe, Kapitel 3.3.
Python 3, numpy, matplotlib, tkinter. --test startet die Modelltests.
B: mT, A: cm², alpha: Grad, Phi: mWb, U: mV; Messpolung wie im Skript vor Kapitel 3.5.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Arc, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"
CONST="Konstant"; LINEAR="Linear"; QUAD="Quadratisch"; INVERSE="Umgekehrt proportional zu A"
PROFILES=(CONST,LINEAR,QUAD)
DEFAULTS=dict(B0=100.,B1=300.,A0=80.,A1=30.,alpha0=0.,alpha1=120.,n=100.,T=4.,t=0.,t1=0.)
DEFAULT_MODES=dict(B=LINEAR,A=LINEAR,alpha=CONST)
PRESETS={
 "B ändert sich":(dict(B0=100.,B1=300.,A0=50.,alpha0=0.),dict(B=LINEAR,A=CONST,alpha=CONST)),
 "A ändert sich":(dict(B0=200.,A0=20.,A1=80.,alpha0=0.),dict(B=CONST,A=LINEAR,alpha=CONST)),
 "B und A ändern sich":(dict(B0=100.,B1=300.,A0=80.,A1=30.,alpha0=0.),DEFAULT_MODES),
 "Fluss bleibt konstant":(dict(B0=100.,A0=80.,A1=20.,alpha0=0.),dict(B=INVERSE,A=LINEAR,alpha=CONST)),
 "Spule wird gedreht":(dict(B0=200.,A0=50.,alpha0=0.,alpha1=180.),dict(B=CONST,A=CONST,alpha=LINEAR)),
 "Alle drei Größen ändern sich":(dict(B0=100.,B1=300.,A0=40.,A1=80.,alpha0=0.,alpha1=150.),dict(B=LINEAR,A=QUAD,alpha=LINEAR))
}
PARAMS=[
 ("B0",0.,800.,5.,1),("B1",0.,800.,5.,1),
 ("A0",5.,100.,1.,1),("A1",5.,100.,1.,1),
 ("alpha0",0.,180.,1.,1),("alpha1",0.,180.,1.,1),
 ("n",1.,500.,1.,0),("T",.2,15.,.1,2)
]
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def adaptive(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=fmt(v,digits)
    return s.rstrip("0").rstrip(",") if digits else s
def profile(p,key,mode,t):
    t=np.asarray(t,dtype=float);T=p["T"];u=np.clip(t/T,0.,1.);a=p[key+"0"];d=p[key+"1"]-a
    if mode==CONST:return np.full_like(t,a),np.zeros_like(t)
    if mode==QUAD:return a+d*u*u,2*d*u/T
    return a+d*u,np.full_like(t,d/T)
def model(p,m,t):
    A,dA=profile(p,"A",m["A"],t)
    a,da=profile(p,"alpha",m["alpha"],t)
    if m["B"]==INVERSE:
        B=p["B0"]*p["A0"]/A;dB=-B*dA/A
    else:B,dB=profile(p,"B",m["B"],t)
    rad=np.deg2rad(a);dar=np.deg2rad(da);cos=np.cos(rad);sin=np.sin(rad)
    # One winding: mT*cm² -> 10^-4 mWb. d(mWb)/dt = mV.
    Aperp=A*cos
    phi=B*Aperp*1e-4
    UB=p["n"]*A*cos*dB*1e-4
    UA=p["n"]*B*cos*dA*1e-4
    Ua=-p["n"]*B*A*sin*dar*1e-4
    U=UB+UA+Ua
    return dict(B=B,A=A,alpha=a,dB=dB,dA=dA,dalpha=da,Aperp=Aperp,phi=phi,UB=UB,UA=UA,Ua=Ua,U=U)
def secant(p,m,t1,t2):
    if t2-t1<=1e-10:return None
    d=float(model(p,m,t2)["phi"]-model(p,m,t1)["phi"])
    return dict(t1=t1,t2=t2,dt=t2-t1,dphi=d,slope=d/(t2-t1),mean=p["n"]*d/(t2-t1))
def trace(p,m,end):
    end=max(0.,min(p["T"],end));N=max(2,math.ceil(300*end/p["T"])+1) if end>0 else 1
    t=np.linspace(0,end,N);return t,model(p,m,t)
def arrow(ax,p,q,color=GREEN,lw=2,scale=12):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=color,zorder=6))
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11,color=INK,pad=8)
def schematic(ax,p,r):
    ax.set(xlim=(-5.5,5.5),ylim=(-3.75,3.8),aspect="equal");ax.axis("off");title(ax,"Spule im homogenen Magnetfeld – Seitenansicht")
    B,A,a=(float(r[k]) for k in ("B","A","alpha"));rad=math.radians(a)
    normal=np.array([math.cos(rad),math.sin(rad)])
    tangent=np.array([-math.sin(rad),math.cos(rad)])
    L=2.65*A/100 # fixed schematized depth, scaled side length
    # Field line density represents B qualitatively (fixed direction).
    if B>0:
        nlines=min(9,max(2,2+round(B/100)))
        for y in np.linspace(-2.8,2.8,nlines):
            ax.plot([-4.9,4.9],[y,y],color=BLUE,alpha=.27,lw=1.)
            arrow(ax,(-4.65,y),(-3.85,y),BLUE,1.3,9)
        ax.text(-4.4,3.06,r"$\vec B$",color=BLUE,fontsize=12,ha="center")
    else:ax.text(-4.4,3.06,r"$B=0$",color=BLUE,fontsize=10,ha="center")
    # Edge-on rectangular coil whose normal rotates in the plane of the drawing.
    P=-L*tangent;Q=L*tangent
    ax.plot([P[0],Q[0]],[P[1],Q[1]],color=ORANGE,lw=6,solid_capstyle="round",zorder=4)
    for off in (-.11,.11):
        o=normal*off
        ax.plot([P[0]+o[0],Q[0]+o[0]],[P[1]+o[1],Q[1]+o[1]],color="#905a30",lw=1,zorder=5)
    ax.text(*((Q if Q[1]>P[1] else P)+np.array([.18,.27])),r"$A$",color=ORANGE,fontsize=12,zorder=7)
    ax.plot([0,2.1],[0,0],ls="--",color=INK,lw=.9)
    arrow(ax,(0,0),tuple(normal*2.35),GREEN,2.1,13)
    ax.text(*(normal*2.65+np.array([.05,.10])),r"$\vec n_A$",color=GREEN,fontsize=12,ha="center",zorder=8)
    if a>2:
        ax.add_patch(Arc((0,0),1.7,1.7,theta1=0,theta2=a,color=INK,lw=1.1,zorder=7))
        q=math.radians(a/2);ax.text(1.13*math.cos(q),1.13*math.sin(q),r"$\alpha$",ha="center",va="center",color=INK,fontsize=11)
    else:ax.text(1.03,-.33,r"$\alpha=0^\circ$",color=INK,ha="center",fontsize=9)
    # Side projection on plane perpendicular to B, drawn to the right for clarity.
    x=4.2;yb=abs(L*math.cos(rad))
    ax.plot([x,x],[-L,L],color="#a4b4bc",lw=1,ls="--")
    if yb>1e-9:ax.plot([x,x],[-yb,yb],color=GREEN,lw=6,solid_capstyle="butt")
    else:ax.plot(x,0,"o",color=GREEN,ms=5)
    ax.text(x,3.06,r"$|A_\perp|$",color=GREEN,fontsize=11,ha="center")
    ax.text(x,-3.18,adaptive(abs(float(r["Aperp"])))+" cm²",color=GREEN,fontsize=9,ha="center")
    ax.text(-5.1,-3.4,"Spulenebene (Seitenansicht)",color=ORANGE,fontsize=9,ha="left")
def draw(fig,p,m,show_secant=True,show_tangent=False,show_parts=True):
    fig.clear();fig.set_facecolor("white");t=p["t"];T=p["T"];r=model(p,m,t);me=secant(p,m,min(t,p["t1"]),t)
    gs=fig.add_gridspec(1,2,left=.035,right=.98,bottom=.07,top=.93,width_ratios=[1,1.25],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.15,1.3],hspace=.19)
    ax=fig.add_subplot(lg[0]);schematic(ax,p,r)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Momentanwerte und Induktionsgesetz")
    rows=[(r"$B$",adaptive(float(r["B"]))+" mT",BLUE),(r"$A$",adaptive(float(r["A"]))+" cm²",ORANGE),(r"$\alpha$",adaptive(float(r["alpha"]))+"°",GREEN),(r"$\Phi$",adaptive(float(r["phi"]))+" mWb",INK)]
    if show_parts:rows += [(r"$U_B=nA\cos\alpha\,\dot B$",adaptive(float(r["UB"]))+" mV",BLUE),(r"$U_A=nB\cos\alpha\,\dot A$",adaptive(float(r["UA"]))+" mV",ORANGE),(r"$U_\alpha=-nBA\sin\alpha\,\dot\alpha$",adaptive(float(r["Ua"]))+" mV",GREEN)]
    rows += [(r"$U_{\mathrm{ind}}$",adaptive(float(r["U"]))+" mV",PURPLE)]
    if show_secant:rows += [(r"$\Delta\Phi/\Delta t$",adaptive(me["slope"])+" mWb/s" if me else "—",RED),(r"$\overline{U}_{\mathrm{ind}}$",adaptive(me["mean"])+" mV" if me else "—",RED)]
    for i,(label,val,c) in enumerate(rows):
        yy=.96-i*.067
        info.text(.025,yy,label,va="center",fontsize=9.4,color=c);info.text(.98,yy,val,va="center",ha="right",fontsize=9.4,color=c)
        info.axhline(yy-.034,xmin=.02,xmax=.98,color="#e1e7eb",lw=.7)
    info.text(.02,.17,r"$\Phi=BA\cos\alpha$",color=INK,fontsize=13)
    info.text(.02,.075,r"$U_{\mathrm{ind}}=n\,\frac{\mathrm{d}\Phi}{\mathrm{d}t}=U_B+U_A+U_\alpha$",color=INK,fontsize=12)
    info.text(.02,-.015,"Messpolung vor Lenz; Winkelableitung im Bogenmaß.",color="#647784",fontsize=8)
    rg=gs[1].subgridspec(3,1,height_ratios=[1,1.25,1.25],hspace=.64)
    sub=rg[0].subgridspec(1,3,wspace=.55)
    tt,z=trace(p,m,t);_,full=trace(p,m,T);axes=[]
    def chart(ax,key,label,heading,c,mini=False):
        title(ax,heading);x=tt;y=z[key];ax.plot(x,y,color=c,lw=1.8,zorder=3)
        if key=="U" and show_parts:
            for k,cc,lab in (("UB",BLUE,r"$U_B$"),("UA",ORANGE,r"$U_A$"),("Ua",GREEN,r"$U_\alpha$")):
                ax.plot(x,z[k],color=cc,ls="--",lw=1.15,label=lab)
            ax.legend(loc="upper right",ncol=3,fontsize=7.5,framealpha=.85)
        if mini:
            hi=180. if key=="alpha" else max(float(np.max(full[key])),1.);lo=0.;ax.set_ylim(lo,hi*1.12)
        else:
            keys=("U","UB","UA","Ua") if key=="U" and show_parts else (key,)
            hi=max(.025,*(float(np.max(np.abs(full[k]))) for k in keys))
            ax.set_ylim(-1.18*hi,1.18*hi)
        ax.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=label);ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.7)
        ax.spines[["top","right"]].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(3 if mini else 6));ax.yaxis.set_major_locator(MaxNLocator(3 if mini else 5))
        if key=="alpha":ax.set_yticks([0,90,180])
        f=FuncFormatter(lambda v,pos:adaptive(v));ax.xaxis.set_major_formatter(f);ax.yaxis.set_major_formatter(f);ax.tick_params(labelsize=8);ax.xaxis.label.set_size(9);ax.yaxis.label.set_size(9)
        ax.axvline(t,color=PURPLE,ls="--",lw=.9);ax.plot(t,float(r[key]),"o",color=PURPLE,ms=4,zorder=6,clip_on=False)
        if show_secant and me and key in ("phi","U"):
            a,b=me["t1"],me["t2"];ya=float(model(p,m,a)[key]);yb=float(r[key]);ax.axvline(a,color=RED,ls=":",lw=1);ax.plot(a,ya,"o",color=RED,ms=4,zorder=5)
            if key=="phi":
                ax.plot([a,b],[ya,yb],color=RED,ls="--",lw=1.5)
                ax.plot([a,b,b],[ya,ya,yb],color=RED,ls=":",lw=1.4)
                if b-a>.1*T:ax.text((a+b)/2,ya-.045*hi,r"$\Delta t$",ha="center",va="top",color=RED,fontsize=8)
                if abs(yb-ya)>.12*hi:ax.text(b-.025*T,(ya+yb)/2,r"$\Delta\Phi$",ha="right",va="center",color=RED,fontsize=8)
            else:
                ax.hlines(me["mean"],a,b,color=RED,ls=":",lw=1.5)
        if key=="phi" and show_tangent and t>0:
            x0=max(0,t-.16*T);y0=float(r["phi"])+float(r["U"])/p["n"]*(x0-t)
            ax.plot([x0,t],[y0,float(r["phi"])],color=PURPLE,ls="-.",lw=1.4)
        axes.append(ax)
    for i,(key,label,heading,c) in enumerate([("B",r"$B$ / mT","Flussdichte",BLUE),("A",r"$A$ / cm²","Fläche",ORANGE),("alpha",r"$\alpha$ / °","Winkel",GREEN)]):chart(fig.add_subplot(sub[i]),key,label,heading,c,True)
    chart(fig.add_subplot(rg[1]),"phi",r"$\Phi$ / mWb","Magnetischer Fluss (pro Windung)",INK)
    chart(fig.add_subplot(rg[2]),"U",r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung",PURPLE)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Magnetischer Fluss und allgemeines Induktionsgesetz");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Magnetischer Fluss und allgemeines Induktionsgesetz",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Änderung von Flussdichte, Fläche und Orientierung – einzeln und kombiniert").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();m=DEFAULT_MODES.copy();show_secant=tk.BooleanVar(value=True);show_tangent=tk.BooleanVar(value=False);show_parts=tk.BooleanVar(value=True)
    preset=tk.StringVar(value="B und A ändern sich");mvars={key:tk.StringVar(value=m[key]) for key in m};speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=None;playing=False;last=0.;updating=False;timer=None
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,m,show_secant.get(),show_tangent.get(),show_parts.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def limits(key):
        if key=="t":return (0.,p["T"])
        if key=="t1":return (0.,p["t"])
        return next(x[1:3] for x in PARAMS if x[0]==key)
    def digits(key):return 3 if key in ("t","t1") else next(x[-1] for x in PARAMS if x[0]==key)
    def sync(keys):
        nonlocal updating
        updating=True
        for key in keys:
            fr,scale,sv,ent=controls[key];lo,hi=limits(key)
            scale.configure(from_=lo,to=max(lo+1e-12,hi));scale.set(p[key]);sv.set(fmt(p[key],digits(key)))
            if key=="t1":
                state="normal" if hi>lo else "disabled";scale.configure(state=state);ent.configure(state=state)
        updating=False
    def sync_times():
        p["t1"]=max(0.,min(p["t"],p["t1"]));sync(("t","t1"))
    def set_time(val,first=False):
        key="t1" if first else "t";lo,hi=limits(key);p[key]=max(lo,min(hi,val));sync_times();schedule()
    def change(key,value,from_scale=False):
        if updating:return
        stop()
        if key in ("t","t1"):set_time(value,key=="t1");return
        lo,hi,step,_=next(x[1:] for x in PARAMS if x[0]==key)
        if from_scale:value=round(value/step)*step
        if key=="n":value=round(value)
        value=max(lo,min(hi,value))
        if p[key]!=value:
            p[key]=value;p["t"]=p["t1"]=0.;preset.set("Eigene Einstellungen")
        sync((key,));sync_times();schedule()
    def add_control(parent,key,label,unit=""):
        lo,hi=limits(key);frame=ttk.Frame(parent);frame.pack(fill="x",pady=(2,2))
        top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[key],digits(key)));ent=ttk.Entry(top,textvariable=sv,width=8,justify="right");ent.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=max(lo+1e-12,hi),orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[key]=(frame,scale,sv,ent)
        scale.set(p[key]);scale.configure(command=lambda val:change(key,float(val),True))
        def confirm(e=None):
            low,high=limits(key)
            try:val=float(sv.get().strip().replace(",","."))
            except ValueError:val=float("nan")
            if not math.isfinite(val) or not low-1e-9<=val<=high+1e-9:sv.set(fmt(p[key],digits(key)));return
            if abs(val-p[key])>.0005:change(key,val)
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,3))
    combo=ttk.Combobox(panel,textvariable=preset,values=tuple(PRESETS)+("Eigene Einstellungen",),state="readonly");combo.pack(fill="x")
    combo.bind("<<ComboboxSelected>>",lambda e:choose_preset())
    ttk.Separator(panel).pack(fill="x",pady=6)
    ttk.Label(panel,text="Messung und Wiedergabe",font=("Arial",11,"bold")).pack(anchor="w")
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=(4,4))
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    add_control(panel,"t","t","s");add_control(panel,"t1","t₁","s")
    ttk.Checkbutton(panel,text="Sekante / Steigungsdreieck",variable=show_secant,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Tangente",variable=show_tangent,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Einzelbeiträge zur Induktionsspannung",variable=show_parts,command=schedule).pack(anchor="w")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w",pady=(3,0))
    ttk.Combobox(panel,textvariable=speed,values=("0,25","0,5","1,0","2,0"),state="readonly",width=10).pack(anchor="w")
    for key,heading,lab,unit in (("B","Magnetische Flussdichte","B","mT"),("A","Spulenfläche","A","cm²"),("alpha","Winkel zwischen Feld und Normale","α","°")):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=heading,font=("Arial",11,"bold")).pack(anchor="w")
        box=ttk.Combobox(panel,textvariable=mvars[key],values=PROFILES+(INVERSE,) if key=="B" else PROFILES,state="readonly");box.pack(fill="x",pady=2);box.bind("<<ComboboxSelected>>",lambda e,k=key:profile_changed(k))
        add_control(panel,key+"0",lab+"₀",unit);add_control(panel,key+"1",lab+"₁",unit)
    ttk.Separator(panel).pack(fill="x",pady=6)
    ttk.Label(panel,text="Weitere Größen",font=("Arial",11,"bold")).pack(anchor="w")
    add_control(panel,"n","n");add_control(panel,"T","T","s")
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Klick: Messzeitpunkt. Umschalt-Klick: Intervallbeginn. α ist der Winkel zwischen Flächennormale und Feld. Bei B ∝ 1/A wird B aus A berechnet.",wraplength=275,foreground="#647784").pack(anchor="w",pady=4)
    def stop():
        nonlocal playing,timer
        playing=False;play.configure(text="Start")
        if timer is not None:root.after_cancel(timer);timer=None
    def rewind():stop();p["t1"]=0.;set_time(0.)
    def tick():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();t=p["t"]+(now-last)*float(speed.get().replace(",","."));last=now;set_time(t)
        if t>=p["T"]:stop()
        else:timer=root.after(40,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if p["t"]>=p["T"]-1e-8:p["t1"]=0.;set_time(0.)
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(40,tick)
    def wave_ui():
        for key in m:
            _,scale,_,ent=controls[key+"1"]
            state="disabled" if m[key] in (CONST,INVERSE) else "normal"
            scale.configure(state=state);ent.configure(state=state)
    def profile_changed(key):
        m[key]=mvars[key].get();preset.set("Eigene Einstellungen");wave_ui();rewind()
    def choose_preset():
        if preset.get() not in PRESETS:return
        vals,modes=PRESETS[preset.get()];stop();p.update(DEFAULTS);p.update(vals);m.update(modes)
        for k in m:mvars[k].set(m[k])
        sync(controls);wave_ui();sync_times();schedule()
    def reset():
        preset.set("B und A ändern sich");show_secant.set(True);show_tangent.set(False);show_parts.set(True);speed.set("1,0");choose_preset()
    def press(e):
        nonlocal drag
        if e.inaxes in axes and e.xdata is not None:
            stop();drag=("shift" in (e.key or "")) or e.button==3;set_time(e.xdata,drag)
    def move(e):
        if drag is not None and e.inaxes in axes and e.xdata is not None:set_time(e.xdata,drag)
    def release(e):
        nonlocal drag
        drag=None
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    wave_ui();sync_times();refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_units(self):
        p=dict(DEFAULTS,B0=200.,A0=50.,alpha0=0.,n=100.);m=dict(B=CONST,A=CONST,alpha=CONST)
        r=model(p,m,1.);self.assertAlmostEqual(r["phi"],1.);self.assertAlmostEqual(r["U"],0.)
    def test_individual(self):
        p=dict(DEFAULTS,B0=100.,B1=300.,A0=50.,A1=90.,T=4.,n=100.)
        self.assertAlmostEqual(model(p,dict(B=LINEAR,A=CONST,alpha=CONST),2.)["U"],25.)
        self.assertAlmostEqual(model(p,dict(B=CONST,A=LINEAR,alpha=CONST),2.)["U"],10.)
    def test_product_rule(self):
        p=DEFAULTS.copy();m=DEFAULT_MODES.copy()
        for t in (.2,1.5,2.4,3.8):
            r=model(p,m,t);self.assertAlmostEqual(r["U"],r["UB"]+r["UA"]);self.assertAlmostEqual(r["U"],p["n"]*(model(p,m,t+1e-5)["phi"]-model(p,m,t-1e-5)["phi"])/2e-5,places=7)
    def test_constant_flux(self):
        for amode in (CONST,LINEAR,QUAD):
            m=dict(B=INVERSE,A=amode,alpha=CONST);r=model(DEFAULTS,m,np.linspace(0,4,50));np.testing.assert_allclose(r["phi"],.8,atol=1e-12);np.testing.assert_allclose(r["U"],0,atol=1e-12);np.testing.assert_allclose(r["UB"],-r["UA"],atol=1e-12)
    def test_angle(self):
        p=dict(DEFAULTS,alpha0=0.,alpha1=180.,B0=200.,A0=50.,T=4.,n=100.);m=dict(B=CONST,A=CONST,alpha=LINEAR)
        r=model(p,m,[0.,2.,4.]);np.testing.assert_allclose(r["phi"],[1.,0.,-1.],atol=1e-12);np.testing.assert_allclose(r["U"],[0.,-25*math.pi,0.],atol=1e-12)
    def test_all_profiles(self):
        for b in PROFILES+(INVERSE,):
            for a in PROFILES:
                for alpha in PROFILES:
                    p=dict(DEFAULTS,alpha0=20.,alpha1=160.);m=dict(B=b,A=a,alpha=alpha)
                    for t in (.1,2.1,3.9):
                        r=model(p,m,t);expected=p["n"]*(model(p,m,t+1e-5)["phi"]-model(p,m,t-1e-5)["phi"])/2e-5;self.assertAlmostEqual(r["U"],expected,places=6)
                    me=secant(p,m,0.,4.);ts,z=trace(p,m,4.);integral=np.trapezoid(z["U"],ts) if hasattr(np,"trapezoid") else np.trapz(z["U"],ts)
                    self.assertLess(abs(integral-me["mean"]*4),.15)
    def test_progressive(self):
        for t in (0.,.2,2.1,4.):
            ts,z=trace(DEFAULTS,DEFAULT_MODES,t);self.assertTrue(np.all(ts<=t));self.assertAlmostEqual(ts[-1],t)
            for k,v in model(DEFAULTS,DEFAULT_MODES,t).items():self.assertAlmostEqual(z[k][-1],v)
        self.assertIsNone(secant(DEFAULTS,DEFAULT_MODES,1.,1.))
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7.5));c=FigureCanvasAgg(f)
        for vals,m in PRESETS.values():
            p=dict(DEFAULTS,**vals);p["t"]=3.;draw(f,p,m,True,True,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

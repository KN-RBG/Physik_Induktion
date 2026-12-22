#!/usr/bin/env python3
"""Energie des Magnetfeldes – Physik Kursstufe, Kapitel 3.7.
Python 3, numpy, matplotlib, tkinter. --test: Modell- und Darstellungstests.
Analytischer RL-Kreis; Umschaltung auf einen ohmschen Entladekreis.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Arc, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator
INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"; GREY="#7a8791"
ON="Aufbau des Magnetfeldes"; OFF="Abbau des Magnetfeldes"; STATIC="Gespeicherte Energie und Energiedichte"
MU0=4*math.pi*1e-7
DEFAULT=dict(U=6.,L=10.,Rs=5.,Ra=8.,I0=1.2,T=6.,t=0.,t1=0.,N=8.,V=100.,mu=1.)
PARAMS=[
 ("U","U₀","V",1.,30.,.5,1,"Quellenspannung"),
 ("L","L","H",.1,100.,.1,1,"Induktivität"),
 ("Rs","Rₛₚ","Ω",0.,100.,.5,1,"Ohmscher Spulenwiderstand"),
 ("Ra","Rₐ","Ω",1.,100.,.5,1,"Entladewiderstand"),
 ("I0","I","A",-3.,3.,.05,2,"Stromstärke"),
 ("T","T","s",.1,30.,.1,2,"Versuchsdauer"),
 ("N","N","",2.,50.,1.,0,"Anzahl Rechtecke"),
 ("V","V","cm³",10.,2000.,10.,0,"Feldvolumen"),
 ("mu","μᵣ","",1.,1000.,1.,1,"Relative Permeabilität")]
def f(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=f"{v:.{digits}f}".replace(".",",")
    return s.rstrip("0").rstrip(",")
def fmt(v,n):return f"{v:.{n}f}".replace(".",",")
def model(p,t,mode):
    """E = magnetic field energy, P = nonnegative field power (in or out).
    W = energy supplied by source, Qs/Qa = heat in coil/load.
    All units SI."""
    t=np.asarray(t,dtype=float);L=p["L"];Rs=p["Rs"];Ra=p["Ra"];U=p["U"]
    if mode==ON:
        if Rs==0:
            I=U*t/L;dI=np.full_like(t,U/L);E=.5*L*I*I;W=E.copy();Qs=np.zeros_like(t)
        else:
            x=Rs*t/L;z=-np.expm1(-x);I=U/Rs*z;dI=U/L*np.exp(-x);E=.5*L*I*I
            # t - tau*(1-exp(-t/tau)), stable near zero.
            small=x*x*(.5-x/6+x*x/24-x*x*x/120)
            integral=np.where(x<1e-3,small,x-z)
            W=U*U*L/(Rs*Rs)*integral;Qs=np.maximum(0,W-E)
        P=L*I*dI;Psrc=U*I;Ps=Rs*I*I;Pa=np.zeros_like(t);Qa=np.zeros_like(t);E0=0.
    else:
        R=Rs+Ra;I=p["I0"]*np.exp(-R*t/L);dI=-R/L*I;E0=.5*L*p["I0"]**2;E=.5*L*I*I
        released=E0*(-np.expm1(-2*R*t/L));Qs=released*Rs/R;Qa=released*Ra/R;W=np.zeros_like(t)
        P=R*I*I;Psrc=np.zeros_like(t);Ps=Rs*I*I;Pa=Ra*I*I
    return dict(I=I,dI=dI,E=E,P=P,W=W,Qs=Qs,Qa=Qa,Psrc=Psrc,Ps=Ps,Pa=Pa,E0=E0,Uind=-L*dI)
def integral(p,mode,a,b,N):
    a=max(0.,min(a,b));b=max(a,b);h=(b-a)/N
    ts=a+(np.arange(N)+.5)*h;ys=model(p,ts,mode)["P"];v0=model(p,a,mode)["E"];v1=model(p,b,mode)["E"]
    exact=float(v1-v0) if mode==ON else float(v0-v1)
    return dict(ts=ts,ys=ys,dt=h,approx=float(h*np.sum(ys)),exact=exact)
def density(p,I):
    E=.5*p["L"]*np.asarray(I)**2;V=p["V"]*1e-6;rho=E/V;B=np.sign(I)*np.sqrt(2*MU0*p["mu"]*rho)
    return E,rho,B
def trace(p,mode,t):
    t=max(0.,min(t,p["T"]));tau=p["L"]/max(p["Rs"] if mode==ON else p["Rs"]+p["Ra"],1e-12)
    ts=np.unique(np.r_[np.linspace(0,t,700),np.linspace(0,min(t,8*tau),350),t]);return ts,model(p,ts,mode)
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=9)
def line(ax,a,b,c=INK,lw=2,**kw):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=GREEN,lw=2):ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,lw=lw,color=c,zorder=7))
def coil(ax,x,top,h):
    for i in range(5):ax.add_patch(Arc((x,top-(i+.5)*h/5),.72,h/5,theta1=-90,theta2=90,ec=ORANGE,lw=2))
def res(ax,x,y,h=1.0,w=.48):ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,fill=False,ec=INK,lw=2))
def circuit(ax,p,r,mode,maximum):
    title(ax,"Schaltung und Feldenergie");ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off")
    left,right,top,bot=2.2,9.3,6.65,1.3
    # Active circuit only; same coil in both phases.
    line(ax,(left,top),(right,top));line(ax,(left,bot),(right,bot))
    if mode==ON:
        line(ax,(left,top),(left,4.35));line(ax,(left,3.8),(left,bot));line(ax,(left-.36,4.35),(left+.36,4.35),lw=2.5);line(ax,(left-.23,3.8),(left+.23,3.8),lw=2.5)
        ax.text(left-.66,4.35,"+",color=RED,ha="center",va="center",fontsize=13);ax.text(left-.66,3.8,"−",color=BLUE,ha="center",va="center",fontsize=13)
        ax.text(left+.56,4.08,r"$U_0$ = "+f(p["U"])+" V",color=INK,va="center",fontsize=10)
        state="Quelle mit Spule verbunden"
    else:
        res(ax,left,4.0);line(ax,(left,top),(left,4.5));line(ax,(left,3.5),(left,bot));ax.text(left+.45,4,r"$R_{\mathrm{a}}$ = "+f(p["Ra"])+r" $\Omega$",va="center",fontsize=10,color=INK)
        state="Quelle getrennt · geschlossener Entladekreis"
    res(ax,right,5.25,.9);line(ax,(right,top),(right,5.7));line(ax,(right,4.8),(right,4.3));coil(ax,right,4.3,2.4);line(ax,(right,1.9),(right,bot))
    ax.text(right+.44,5.25,r"$R_{\mathrm{Sp}}$"+"\n"+f(p["Rs"])+r" $\Omega$",ha="left",va="center",fontsize=10,color=INK)
    ax.text(right+.55,3.1,r"$L$"+"\n"+f(p["L"])+" H",ha="left",va="center",fontsize=10,color=INK)
    # Schematic field strength visualized by a bar, not drawn as a spatial field.
    frac=max(0.,min(1.,float(r["E"])/max(maximum,1e-12)))
    ax.add_patch(Rectangle((4.8,2.75),3.1,.58,fill=False,ec="#9eb4c2",lw=1))
    ax.add_patch(Rectangle((4.8,2.75),3.1*frac,.58,fc=BLUE,alpha=.72,ec="none"))
    ax.text(6.35,3.56,r"$E_{\mathrm{mag}}$ = "+f(float(r["E"]))+" J",ha="center",color=BLUE,fontsize=11)
    ax.text(6.35,2.41,"bezogen auf Messmaximum",ha="center",color=GREY,fontsize=9)
    if abs(float(r["I"]))>1e-10:
        s=np.sign(r["I"]);arrow(ax,(5.6-.55*s,top),(5.6+.55*s,top),GREEN);ax.text(5.6,top+.25,r"$I$",color=GREEN,ha="center",va="bottom",fontsize=12)
        arrow(ax,(5.6+.55*s,bot),(5.6-.55*s,bot),GREEN)
    ax.text(.55,.46,state,color=GREY,fontsize=9.5,ha="left")
def prepare(ax,head,ylabel,xlim,ylim,xlabel=r"$t$ / s"):
    title(ax,head);ax.set(xlim=xlim,ylim=ylim,xlabel=xlabel,ylabel=ylabel);ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(5));form=FuncFormatter(lambda v,pos:f(v));ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form);ax.tick_params(labelsize=9)
def readouts(ax,rows):
    ax.axis("off")
    for i,(label,val,c) in enumerate(rows):
        yy=.98-i*.089;ax.text(.01,yy,label,va="center",fontsize=10,color=c);ax.text(.99,yy,val,va="center",ha="right",fontsize=10,color=c);ax.axhline(yy-.044,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
def draw_static(fig,p,linearized):
    fig.clear();fig.set_facecolor("white");I=p["I0"];E,rho,B=density(p,I)
    gs=fig.add_gridspec(1,2,left=.035,right=.975,bottom=.10,top=.93,width_ratios=[1,1.15],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1,1],hspace=.12);a=fig.add_subplot(lg[0]);title(a,"Idealisierte lange Spule")
    a.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");a.axis("off");cx,cy=6,4.5;w=7;h=2.3
    a.add_patch(Rectangle((cx-w/2,cy-h/2),w,h,fc="#e8f1f8",ec="#9eb4c2",lw=1.0))
    for x in np.linspace(cx-w/2,cx+w/2,16):a.add_patch(Arc((x,cy),.55,h,theta1=-90,theta2=90,color=ORANGE,lw=1.6))
    if abs(I)>1e-10:
        s=np.sign(I)
        for y in (cy-.55,cy,cy+.55):arrow(a,(cx-2.4*s,y),(cx+2.4*s,y),BLUE)
        a.text(cx,cy+1.6,r"$\vec B$",ha="center",color=BLUE,fontsize=12)
    else:a.text(cx,cy,r"$B=0$",color=BLUE,ha="center",fontsize=12)
    a.text(cx,2.45,r"Feldvolumen $V$ = "+f(p["V"])+r" cm$^3$",color=INK,ha="center",fontsize=11)
    a.text(.45,.4,"Homogenes Feld; geometrische Darstellung schematisch.",color=GREY,fontsize=9)
    info=fig.add_subplot(lg[1]);title(info,"Gespeicherte Energie und Energiedichte")
    rows=[(r"$I$",f(I)+" A",GREEN),(r"$L$",f(p["L"])+" H",INK),(r"$E_{\mathrm{mag}}$",f(float(E))+" J",BLUE),(r"$\rho_{\mathrm{mag}}$",f(float(rho))+" J/m³",PURPLE),(r"$B$",f(float(B)*1000)+" mT",BLUE)]
    readouts(info,rows);info.text(.01,.35,r"$E_{\mathrm{mag}}=\dfrac{1}{2}LI^2$",fontsize=15,color=BLUE)
    info.text(.01,.17,r"$\rho_{\mathrm{mag}}=\dfrac{E_{\mathrm{mag}}}{V}=\dfrac{B^2}{2\mu_0\mu_r}$",fontsize=14,color=PURPLE)
    info.text(.01,.045,r"$B$ aus gewähltem $L$, $I$, $V$ und $\mu_r$ berechnet.",fontsize=8.5,color=GREY)
    ax=fig.add_subplot(gs[1]);z=np.linspace(-3,3,601);yy=.5*p["L"]*z*z;xx=z*z if linearized else z;px=I*I if linearized else I
    prepare(ax,"Magnetische Feldenergie",r"$E_{\mathrm{mag}}$ / J",(0,9.2) if linearized else (-3.15,3.15),(0,max(1e-9,1.1*float(yy.max()))),r"$I^2$ / A$^2$" if linearized else r"$I$ / A")
    ix=np.argsort(xx);ax.plot(xx[ix],yy[ix],color=BLUE,lw=2);ax.plot(px,float(E),"o",color=ORANGE,ms=8,mec="white",mew=.7);return []
def draw(fig,p,mode,rectangles=False,show_components=True,linearized=False):
    if mode==STATIC:return draw_static(fig,p,linearized)
    fig.clear();fig.set_facecolor("white");t=p["t"];t1=min(p["t1"],t);r=model(p,t,mode);ta,full=trace(p,mode,p["T"]);tv,v=trace(p,mode,t);area=integral(p,mode,t1,t,int(p["N"]))
    gs=fig.add_gridspec(1,2,left=.035,right=.98,bottom=.075,top=.93,width_ratios=[1,1.2],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1,1.08],hspace=.14);circuit(fig.add_subplot(lg[0]),p,r,mode,float(np.max(full["E"])))
    info=fig.add_subplot(lg[1]);title(info,"Energie- und Leistungsbilanz")
    ison=mode==ON
    rows=[(r"$I$",f(float(r["I"]))+" A",GREEN),
          (r"$E_{\mathrm{mag}}$",f(float(r["E"]))+" J",BLUE),
          (r"$W_{\mathrm{Q}}$" if ison else r"$E_{\mathrm{mag},0}$",f(float(r["W"] if ison else r["E0"]))+" J",INK),
          (r"$Q_{\mathrm{Sp}}$",f(float(r["Qs"]))+" J",ORANGE)]
    if not ison:rows.append((r"$Q_{\mathrm{a}}$",f(float(r["Qa"]))+" J",RED))
    rows.extend([(r"$P_{\mathrm{auf}}$" if ison else r"$P_{\mathrm{ab}}$",f(float(r["P"]))+" W",PURPLE),
                 (r"$\int_{t_1}^{t} P_{\mathrm{auf}}\,\mathrm{d}t$" if ison else r"$\int_{t_1}^{t} P_{\mathrm{ab}}\,\mathrm{d}t$",f(area["exact"])+" J",PURPLE)])
    if rectangles:rows.append(("Rechtecksumme",f(area["approx"])+" J",PURPLE))
    readouts(info,rows)
    info.text(.01,.21,r"$P_{\mathrm{Q}}=P_{\mathrm{Sp}}+P_{\mathrm{auf}}$" if ison else r"$P_{\mathrm{ab}}=P_{\mathrm{Sp}}+P_{\mathrm{a}}$",fontsize=12,color=INK,va="center")
    info.text(.01,.07,r"$W_{\mathrm{Q}}=Q_{\mathrm{Sp}}+E_{\mathrm{mag}}$" if ison else r"$E_{\mathrm{mag},0}=E_{\mathrm{mag}}+Q_{\mathrm{Sp}}+Q_{\mathrm{a}}$",fontsize=12,color=BLUE,va="center")
    rg=gs[1].subgridspec(2,1,hspace=.47);a=fig.add_subplot(rg[0]);b=fig.add_subplot(rg[1])
    power=[("P",PURPLE,r"$P_{\mathrm{auf}}$" if ison else r"$P_{\mathrm{ab}}$")]
    if show_components:power+=[("Psrc",GREEN,r"$P_{\mathrm{Q}}$"),("Ps",ORANGE,r"$P_{\mathrm{Sp}}$")] if ison else [("Ps",ORANGE,r"$P_{\mathrm{Sp}}$"),("Pa",RED,r"$P_{\mathrm{a}}$")]
    pm=max(.01,*[float(np.max(full[k])) for k,c,lab in power]);prepare(a,"Leistung beim Feldaufbau" if ison else "Leistung beim Feldabbau",r"$P$ / W",(0,p["T"]),(0,1.15*pm))
    if t>t1:
        samples=np.unique(np.r_[t1,t,tv[(tv>=t1)&(tv<=t)]])
        a.fill_between(samples,0,model(p,samples,mode)["P"],color=PURPLE,alpha=.17)
        if rectangles:
            for mid,h in zip(area["ts"],area["ys"]):a.add_patch(Rectangle((mid-area["dt"]/2,0),area["dt"],h,fc="none",ec=PURPLE,lw=.9,alpha=.82))
    for k,c,lab in power:a.plot(tv,v[k],color=c,lw=2,label=lab);a.plot(t,float(r[k]),"o",color=c,ms=4,zorder=6)
    if t1>0:a.axvline(t1,color=PURPLE,ls="--",lw=1)
    a.axvline(t,color=GREY,ls=":",lw=1);a.legend(loc="best",fontsize=8)
    a.text(.02,-.24,r"$P_{\mathrm{auf}}=L I\,\mathrm{d}I/\mathrm{d}t$" if ison else r"$P_{\mathrm{ab}}=U_{\mathrm{ind}}I=-LI\,\mathrm{d}I/\mathrm{d}t$",transform=a.transAxes,color=PURPLE,fontsize=10)
    es=[("E",BLUE,r"$E_{\mathrm{mag}}$"),("Qs",ORANGE,r"$Q_{\mathrm{Sp}}$")]
    if ison:es.append(("W",GREEN,r"$W_{\mathrm{Q}}$"))
    else:es.append(("Qa",RED,r"$Q_{\mathrm{a}}$"))
    em=max(.01,*[float(np.max(full[k])) for k,c,lab in es]);prepare(b,"Energien",r"$E$ / J",(0,p["T"]),(0,1.15*em))
    for k,c,lab in es:b.plot(tv,v[k],color=c,lw=2,label=lab);b.plot(t,float(r[k]),"o",color=c,ms=4,zorder=6)
    if not ison:b.axhline(float(r["E0"]),color=GREY,ls="--",lw=1,label=r"$E_{\mathrm{mag},0}$")
    b.axvline(t,color=GREY,ls=":",lw=1);b.legend(loc="best",fontsize=8)
    return [a,b]

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Energie des Magnetfeldes");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Energie des Magnetfeldes",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Leistung, magnetische Feldenergie und Energiedichte").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();mode=tk.StringVar(value=OFF);rects=tk.BooleanVar(value=False);components=tk.BooleanVar(value=True);lin=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get(),rects.get(),components.get(),lin.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def limits(k):
        if k=="t":return 0.,p["T"]
        if k=="t1":return 0.,p["t"]
        a=next(x for x in PARAMS if x[0]==k);return a[3],a[4]
    def digits(k):return 3 if k in ("t","t1") else next(x[6] for x in PARAMS if x[0]==k)
    def sync(keys):
        nonlocal updating
        updating=True
        for k in keys:
            frame,scale,sv,num=controls[k];lo,hi=limits(k);scale.configure(from_=lo,to=hi if hi>lo else lo+1e-8);scale.set(p[k]);sv.set(fmt(p[k],digits(k)))
        updating=False
    def set_time(v):
        p["t"]=max(0.,min(p["T"],v));p["t1"]=min(p["t1"],p["t"]);sync(("t","t1"));schedule()
    def change(k,v,from_scale=False):
        if updating:return
        if k=="t1":p["t1"]=max(0.,min(p["t"],v));sync(("t1",));schedule();return
        if k=="N":
            p[k]=max(2,min(50,round(v)));sync((k,));schedule();return
        stop()
        if k=="t":set_time(v);return
        a=next(a for a in PARAMS if a[0]==k);lo,hi=limits(k)
        if from_scale:v=round(v/a[5])*a[5]
        v=max(lo,min(hi,v))
        if p[k]!=v:p[k]=v;p["t"]=p["t1"]=0.
        sync((k,"t","t1"));schedule()
    def control(parent,k,lab,unit):
        lo,hi=limits(k);frame=ttk.Frame(parent);frame.pack(fill="x",pady=2);top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=lab,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[k],digits(k)));num=ttk.Entry(top,textvariable=sv,width=8,justify="right");num.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi if hi>lo else lo+1e-8,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[k]=(frame,scale,sv,num)
        scale.set(p[k]);scale.configure(command=lambda val:change(k,float(val),True))
        def confirm(e=None):
            low,high=limits(k)
            try:v=float(sv.get().strip().replace(",","."))
            except ValueError:v=float("nan")
            if not math.isfinite(v) or not low-.0005<=v<=high+.0005:sv.set(fmt(p[k],digits(k)));return
            if abs(v-p[k])>.0005:change(k,v)
        num.bind("<Return>",confirm);num.bind("<FocusOut>",confirm)
    def param(parent,k,desc=None):
        a=next(a for a in PARAMS if a[0]==k);label=ttk.Label(parent,text=desc or a[7]);label.pack(anchor="w",pady=(2,0));control(parent,k,a[1],a[2]);return label
    def section(parent,s):
        ttk.Separator(parent).pack(fill="x",pady=6);ttk.Label(parent,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w",pady=(3,3))
    box=ttk.Combobox(panel,textvariable=mode,values=(ON,OFF,STATIC),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    dynamic=ttk.Frame(panel);section(dynamic,"Messung und Wiedergabe");buttons=ttk.Frame(dynamic);buttons.pack(fill="x",pady=4)
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    control(dynamic,"t","t","s");ttk.Label(dynamic,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(dynamic,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    ttk.Checkbutton(dynamic,text="Weitere Leistungen anzeigen",variable=components,command=schedule).pack(anchor="w",pady=3)
    section(dynamic,"Integration der Leistung");ttk.Label(dynamic,text="Intervallbeginn").pack(anchor="w");control(dynamic,"t1","t₁","s")
    ttk.Checkbutton(dynamic,text="Rechtecksumme anzeigen",variable=rects,command=lambda:rect_ui()).pack(anchor="w",pady=3)
    rframe=ttk.Frame(dynamic);param(rframe,"N")
    ttk.Label(dynamic,text="Fläche von t₁ bis t; Rechtecke verwenden die Intervallmitten.",wraplength=275,foreground=GREY).pack(anchor="w",pady=3)
    staticopt=ttk.Frame(panel);ttk.Checkbutton(staticopt,text="Linearisieren: I²",variable=lin,command=schedule).pack(anchor="w",pady=5)
    params=ttk.Frame(panel);section(params,"Spule");param(params,"L")
    rsframe=ttk.Frame(params);param(rsframe,"Rs")
    onframe=ttk.Frame(params);param(onframe,"U")
    offrame=ttk.Frame(params);param(offrame,"Ra")
    iframe=ttk.Frame(params);ilabel=param(iframe,"I0","Anfangsstromstärke")
    statframe=ttk.Frame(params);section(statframe,"Idealisiertes Feld");param(statframe,"V");param(statframe,"mu")
    tframe=ttk.Frame(params);param(tframe,"T")
    resetbtn=ttk.Button(panel,text="Zurücksetzen",command=lambda:reset())
    resetbtn.pack(fill="x",pady=7)
    def rect_ui():
        if rects.get():
            if not rframe.winfo_manager():rframe.pack(fill="x",before=dynamic.winfo_children()[-1])
        else:rframe.pack_forget()
        schedule()
    def wave_ui():
        isstatic=mode.get()==STATIC
        dynamic.pack_forget();staticopt.pack_forget();params.pack_forget()
        (staticopt if isstatic else dynamic).pack(fill="x",before=resetbtn);params.pack(fill="x",before=resetbtn)
        for fr in (rsframe,onframe,offrame,iframe,statframe,tframe):fr.pack_forget()
        if not isstatic:rsframe.pack(fill="x")
        if mode.get()==ON:onframe.pack(fill="x")
        if mode.get()==OFF:offrame.pack(fill="x")
        if mode.get()!=ON:
            ilabel.configure(text="Stromstärke" if isstatic else "Anfangsstromstärke");iframe.pack(fill="x")
        if isstatic:statframe.pack(fill="x")
        else:tframe.pack(fill="x")
        rect_ui()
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
        if p["t"]>=p["T"]-1e-8:rewind()
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(40,tick)
    def changed():stop();p["t"]=p["t1"]=0.;wave_ui();sync(controls);schedule()
    def reset():
        stop();p.update(DEFAULT);mode.set(OFF);rects.set(False);components.set(True);lin.set(False);speed.set("1,0");wave_ui();sync(controls);schedule()
    def press(e):
        nonlocal drag
        if e.inaxes in axes and e.xdata is not None and e.button==1:stop();drag=True;set_time(e.xdata)
    def move(e):
        if drag and e.inaxes in axes and e.xdata is not None:set_time(e.xdata)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    wave_ui();sync(controls);refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_on(self):
        p=DEFAULT;t=np.linspace(0,8,601);r=model(p,t,ON);np.testing.assert_allclose(r["Psrc"],r["Ps"]+r["P"],atol=1e-12);np.testing.assert_allclose(r["W"],r["E"]+r["Qs"],atol=1e-12)
    def test_ideal_on(self):
        p=dict(DEFAULT,Rs=0);r=model(p,2,ON);self.assertAlmostEqual(r["I"],p["U"]*2/p["L"]);self.assertEqual(r["Qs"],0);self.assertEqual(r["W"],r["E"]);self.assertAlmostEqual(r["P"],r["Psrc"])
    def test_off(self):
        p=DEFAULT;t=np.linspace(0,8,601);r=model(p,t,OFF);np.testing.assert_allclose(r["E"]+r["Qs"]+r["Qa"],r["E0"],atol=1e-12);np.testing.assert_allclose(r["P"],r["Ps"]+r["Pa"],atol=1e-12)
        self.assertAlmostEqual(r["I"][0],p["I0"]);self.assertAlmostEqual(r["P"][0],(p["Rs"]+p["Ra"])*p["I0"]**2)
    def test_reverse(self):
        p=DEFAULT;r=model(p,1,OFF);s=model(dict(p,I0=-p["I0"]),1,OFF);self.assertAlmostEqual(r["E"],s["E"]);self.assertAlmostEqual(r["P"],s["P"]);self.assertAlmostEqual(r["I"],-s["I"])
    def test_area(self):
        p=DEFAULT
        for mode in (ON,OFF):
            a=integral(p,mode,.3,2,10000);self.assertAlmostEqual(a["approx"],a["exact"],delta=1e-6);self.assertAlmostEqual(integral(p,mode,1,1,8)["exact"],0.)
    def test_density(self):
        p=DEFAULT;E,rho,B=density(p,p["I0"]);self.assertAlmostEqual(E,.5*p["L"]*p["I0"]**2);self.assertAlmostEqual(rho,B**2/(2*MU0*p["mu"]));self.assertAlmostEqual(rho,E/(p["V"]*1e-6));self.assertAlmostEqual(density(p,-p["I0"])[0],E)
    def test_trace(self):
        p=DEFAULT;t,r=trace(p,ON,1.3);self.assertAlmostEqual(t[-1],1.3);self.assertTrue(np.all(t<=1.3))
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,7.5));c=FigureCanvasAgg(fig)
        for m in (ON,OFF,STATIC):
            draw(fig,dict(DEFAULT,t=3.,t1=.5),m,True,True,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

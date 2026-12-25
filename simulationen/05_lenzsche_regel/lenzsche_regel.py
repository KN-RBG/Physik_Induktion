#!/usr/bin/env python3
"""Lenz'sche Regel – Kursstufe, Abschnitt 3.5.
Python 3, numpy, matplotlib, tkinter. --test: Modelltests.
Vorzeichen: U = - d(Phi Verkettung)/dt, konventionelle Stromrichtung.
Ohmsche Näherung (Selbstinduktion vernachlässigt).
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Arc, Circle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"; MU0=4*math.pi*1e-7
ROD="Leiterstab auf Schienen"; MAGNET="Magnet und Leiterschleife"
FREE="Freie Bewegung"; DRIVEN="Vorgegebene Geschwindigkeit"
APPROACH="Annähern"; RETREAT="Entfernen"
DEFAULTS=dict(B=500.,l=50.,mass=100.,v0=1.,R=.8,T=4.,r=3.,lm=5.,moment=.8,n=150.,far=18.,near=2.,v=.3,pol=1,t=0.)
PARAMS=[
 ("B","B","mT",-800.,800.,10.,0),("l","l","cm",10.,80.,1.,1),("mass","m","g",20.,500.,5.,0),
 ("v0","v₀","m/s",-2.,2.,.05,2),("T","T","s",.5,10.,.1,2),
 ("r","r","cm",1.5,8.,.1,1),("lm","lₘ","cm",1.,12.,.5,1),("moment","mₘ","A·m²",.1,3.,.05,2),
 ("n","n","",1.,500.,1.,0),("far","hₘₐₓ","cm",12.,50.,.5,1),("near","hₘᵢₙ","cm",.5,10.,.5,1),("v","v","m/s",.05,2.,.05,2),
 ("R","R","Ω",.1,20.,.1,2)
]
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def adaptive(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=fmt(v,digits)
    return s.rstrip("0").rstrip(",") if digits else s
def duration(p,mode):
    return p["T"] if mode==ROD else (p["far"]-p["near"])/100/p["v"]
def rod(p,t,closed,drive):
    t=np.asarray(t,dtype=float);B=p["B"]/1000;l=p["l"]/100;m=p["mass"]/1000;R=p["R"];v0=p["v0"]
    k=(B*l)**2/R if closed else 0.
    if drive==FREE and k>0:
        v=v0*np.exp(-k*t/m);x=v0*(-np.expm1(-k*t/m))/(k/m)
    else:v=np.full_like(t,v0);x=v0*t
    U=B*l*v;I=U/R if closed else np.zeros_like(v)
    F=-B*l*I;P=R*I*I;Ek=.5*m*v*v
    if drive==FREE:
        Q=.5*m*v0*v0-Ek;W=np.zeros_like(v)
    else:Q=P*t;W=Q
    return dict(v=v,x=x,U=U*1000,I=I*1000,F=F*1000,P=P*1000,Ek=Ek*1000,Q=Q*1000,W=W*1000)
def turn_flux(x,R,lm,m):
    xp=x+lm/2;xm=x-lm/2;fac=MU0*m/(2*lm)
    F=lambda q:q/np.sqrt(R*R+q*q)
    dF=lambda q:R*R/(R*R+q*q)**1.5
    return fac*(F(xp)-F(xm)),fac*(dF(xp)-dF(xm))
def magnet(p,t,closed,direction):
    t=np.asarray(t,dtype=float);sg=1. if direction==APPROACH else -1.
    v=np.full_like(t,sg*p["v"]);h=(p["far"] if sg>0 else p["near"])/100-v*t
    x=-h-p["lm"]/200;radius=p["r"]/100
    phi,der=turn_flux(x,radius,p["lm"]/100,p["moment"]*p["pol"])
    U=-p["n"]*der*v;I=U/p["R"] if closed else np.zeros_like(v)
    F=p["n"]*der*I;Bind=MU0*p["n"]*I/(2*radius);P=p["R"]*I*I
    return dict(v=v,x=x,h=h,phi=phi*1000,dphi=der*v*1000,U=U*1000,I=I*1000,F=F*1000,Bind=Bind*1000,P=P*1000)
def model(p,mode,t,closed=True,drive=FREE,direction=APPROACH):
    return rod(p,t,closed,drive) if mode==ROD else magnet(p,t,closed,direction)
def trace(p,mode,end,closed,drive,direction):
    T=duration(p,mode);end=max(0.,min(T,end));n=max(2,math.ceil(500*end/T)+1) if end>0 else 1
    t=np.linspace(0,end,n);return t,model(p,mode,t,closed,drive,direction)
def arrow(ax,a,b,c=GREEN,lw=2,scale=12):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=c,zorder=6))
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=8)
def rod_diagram(ax,p,r,closed,drive):
    ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off");title(ax,"Leiterstab auf Schienen")
    xl,xr=1.5,10.75;yt,yb=6.7,1.8;c=B=p["B"]
    # Field symbols and transparent homogeneous field area.
    if B!=0:
        ax.add_patch(Rectangle((2.3,1.34),8.62,5.84,fc="#e9f2f7",ec="#a9c5d5",lw=.7,zorder=0))
        for x in np.linspace(2.75,10.47,11):
            for y in np.linspace(1.7,6.83,6):ax.text(x,y,"×" if B>0 else "·",color=BLUE,alpha=.52,ha="center",va="center",fontsize=13,zorder=0)
        ax.text(2.3,7.23,r"$\vec B$ "+("(in die Ebene)" if B>0 else "(aus der Ebene)"),ha="left",color=BLUE,fontsize=9.5)
    else:ax.text(2.3,7.23,r"$B=0$",ha="left",va="center",color=BLUE,fontsize=10)
    # Rails with sliding conducting rod, series switch and resistor.
    smax=max(abs(p["v0"])*p["T"],.1)
    x=6.75+3.45*float(r["x"])/smax
    wire=dict(color=INK,lw=2.,zorder=3)
    ax.plot([xl,xr],[yt,yt],**wire);ax.plot([xl,xr],[yb,yb],**wire)
    ax.plot([xl,xl],[yt,5.6],**wire);ax.plot([xl,xl],[4.5,3.55],**wire)
    ax.add_patch(Rectangle((xl-.24,4.5),.48,1.1,fc="white",ec=INK,lw=1.6,zorder=4));ax.text(xl-.44,5.05,r"$R$",ha="right",va="center",color=INK,fontsize=11)
    ax.plot([xl,xl],[2.5,yb],**wire)
    for yy in (2.5,3.55):ax.add_patch(Circle((xl,yy),.07,fc=INK,zorder=5))
    ax.plot([xl,xl if closed else xl+.55],[2.5,3.55 if closed else 3.40],**wire)
    ax.text(xl-.4,3.03,"S",ha="right",va="center",color=INK,fontsize=10)
    ax.plot([x,x],[yb,yt],color=INK,lw=7,solid_capstyle="round",zorder=5)
    ax.plot([x,x],[yb,yt],color="#b6c3ca",lw=4,solid_capstyle="round",zorder=5)
    for yy in (yt,yb):ax.add_patch(Circle((x,yy),.07,fc=INK,zorder=6))
    v=float(r["v"]);I=float(r["I"]);F=float(r["F"]);U=float(r["U"])
    if abs(v)>1e-9:
        sign=np.sign(v);length=.9+min(.9,abs(v)*.45)
        arrow(ax,(x,7.6),(x+sign*min(length,11.8-x if sign>0 else x-.2),7.6),GREEN)
        ax.text(x,7.88,r"$\vec v$",color=GREEN,fontsize=11,ha="center")
    if abs(F)>1e-9:
        sign=np.sign(F);length=min(1.6,.65+abs(F)/400)
        arrow(ax,(x,4.1),(x+sign*length,4.1),RED,2.4);ax.text(x+sign*length*.55,4.42,r"$\vec F_{\mathrm{mag}}$",color=RED,ha="center",fontsize=10)
    if abs(U)>1e-9:
        ax.text(x+.27,yt+.20,"+" if U>0 else "−",color=RED if U>0 else BLUE,fontsize=13)
        ax.text(x+.27,yb-.44,"−" if U>0 else "+",color=BLUE if U>0 else RED,fontsize=13)
    if abs(I)>1e-9:
        sg=np.sign(I);xm=(xl+x)/2
        arrow(ax,(xm+.55*sg,yt),(xm-.55*sg,yt),ORANGE);arrow(ax,(xm-.55*sg,yb),(xm+.55*sg,yb),ORANGE)
        arrow(ax,(x,3.25-.50*sg),(x,3.25+.50*sg),ORANGE)
        ax.text(xm,yt+.26,r"$I_{\mathrm{ind}}$",color=ORANGE,fontsize=10,ha="center")
        ax.text(6.6,.72,"Bremskraft entgegen der Bewegung",color=RED,fontsize=10,ha="center")
    else:ax.text(6.6,.72,r"$I_{\mathrm{ind}}=0$; keine magnetische Bremskraft",color=INK,fontsize=10,ha="center")
    ax.text(1.0,8.02,"Schalter "+("geschlossen" if closed else "offen"),color=INK,fontsize=10,ha="left")
def magnet_diagram(ax,p,r,closed,direction,show_fields=True):
    ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off");title(ax,"Stabmagnet und Induktionsspule")
    xring=9.3;y=5.5;h=float(r["h"])*100
    # Compress axial display to available distance; fixed coil aperture.
    scale=5.8/(p["far"]+p["lm"])
    right=xring-max(.55,h*scale);left=right-max(1.1,p["lm"]*scale);left=max(.3,left);width=right-left
    mh=.48;pol=p["pol"];mid=(left+right)/2
    ax.plot([.35,11.6],[y,y],ls="--",color="#a4b4bc",lw=.8,zorder=0)
    ax.add_patch(Rectangle((left,y-mh),width/2,2*mh,fc=GREEN if pol==1 else RED,ec=INK,lw=1,zorder=3))
    ax.add_patch(Rectangle((mid,y-mh),width/2,2*mh,fc=RED if pol==1 else GREEN,ec=INK,lw=1,zorder=3))
    for xx,lab in ((left+width/4,"S" if pol==1 else "N"),(right-width/4,"N" if pol==1 else "S")):
        ax.text(xx,y+(.0 if width>.75 else .77),lab,ha="center",va="center",color="white" if width>.75 else INK,fontsize=9,fontweight="bold",zorder=5)
    rr=1.35+.3*(p["r"]-3)/5
    # Side view, copper loop front/rear as parallel lines.
    for dx in (-.08,.08):
        ax.add_patch(Arc((xring+dx,y),.30,2*rr,theta1=0,theta2=360,color=ORANGE,lw=2,zorder=4))
    ax.text(xring,7.78,r"Spule ($n$ Windungen)",ha="center",va="center",color=ORANGE,fontsize=9.5)
    # Dimension line below the entire coil, not through the coil body.
    dy=3.78
    ax.plot([right,xring],[dy,dy],color="#8292a0",lw=.85,zorder=2)
    for xx in (right,xring):
        ax.plot([xx,xx],[dy-.10,dy+.10],color="#8292a0",lw=.85,zorder=2)
    ax.text((right+xring)/2,dy-.18,adaptive(h)+" cm",ha="center",va="top",fontsize=9,color=INK)
    v=float(r["v"]);F=float(r["F"]);I=float(r["I"])
    vend=min(xring-.45,mid+np.sign(v)*.85)
    arrow(ax,(mid,y+1.12),(vend,y+1.12),GREEN)
    ax.text((mid+vend)/2,y+1.42,r"$\vec v$",ha="center",va="bottom",color=GREEN,fontsize=10)
    if abs(F)>1e-9:
        fend=min(xring-.45,mid+np.sign(F)*.85)
        arrow(ax,(mid,y-1.10),(fend,y-1.10),RED,2.2)
        ax.text(min(mid,fend)-.16,y-1.10,r"$\vec F_{\mathrm{mag}}$",ha="right",va="center",color=RED,fontsize=9)
    if show_fields:
        sg=p["pol"];arrow(ax,(xring-.55*sg,y+.30),(xring+.55*sg,y+.30),BLUE,1.8)
        ax.text(xring+.88,y+.30,r"$\vec B_{\mathrm{ext}}$",ha="left",color=BLUE,fontsize=10)
        if abs(I)>1e-9:
            sg=np.sign(I);arrow(ax,(xring-.55*sg,y-.22),(xring+.55*sg,y-.22),GREEN,1.8)
            ax.text(xring+.88,y-.22,r"$\vec B_{\mathrm{ind}}$",ha="left",va="center",color=GREEN,fontsize=10)
    # Separate front view from magnet side. Positive current clockwise.
    cx,cy=4.2,1.70;rad=1.10
    if closed:ax.add_patch(Circle((cx,cy),rad,ec=ORANGE,fc="none",lw=2,zorder=3))
    else:
        ax.add_patch(Arc((cx,cy),2*rad,2*rad,theta1=33,theta2=327,color=ORANGE,lw=2,zorder=3))
        sx=cx+rad*math.cos(math.radians(33));sy=rad*math.sin(math.radians(33))
        ax.plot([sx,sx+.48],[cy-sy,cy+sy*.68],color=ORANGE,lw=2,zorder=3)
        for yy in (cy-sy,cy+sy):ax.add_patch(Circle((sx,yy),.055,fc=ORANGE,zorder=5))
    ax.text(cx,3.06,"Blick vom Magneten auf die Spule",ha="center",fontsize=9,color=INK)
    if show_fields:
        ax.text(cx-.38,cy+.15,"⊗" if p["pol"]>0 else "⊙",ha="center",va="center",fontsize=16,color=BLUE)
        ax.text(cx-.38,cy-.29,r"$B_{\mathrm{ext}}$",ha="center",va="center",fontsize=8,color=BLUE)
    if abs(I)>1e-9:
        sg=np.sign(I);phi=math.radians(47)
        a=(cx+rad*math.cos(phi+sg*.38),cy+rad*math.sin(phi+sg*.38));b=(cx+rad*math.cos(phi),cy+rad*math.sin(phi))
        arrow(ax,a,b,ORANGE,2.2,14)
        ax.text(cx+1.45,cy+.55,r"$I_{\mathrm{ind}}$",color=ORANGE,ha="left",fontsize=10)
        if show_fields:
            ax.text(cx+.38,cy+.15,"⊗" if I>0 else "⊙",ha="center",va="center",fontsize=16,color=GREEN)
            ax.text(cx+.38,cy-.29,r"$B_{\mathrm{ind}}$",ha="center",va="center",fontsize=8,color=GREEN)
    ax.text(7.5,2.3,"Stromkreis "+("geschlossen" if closed else "offen"),ha="left",fontsize=10,color=INK)
    if abs(I)>1e-9:
        ax.text(7.5,1.65,"Abstoßung" if direction==APPROACH else "Anziehung",ha="left",fontsize=12,color=RED,fontweight="bold")
        ax.text(7.5,1.18,"Kraft entgegen der Bewegung",ha="left",fontsize=9,color=INK)
    else:ax.text(7.5,1.65,r"$I_{\mathrm{ind}}=0$",ha="left",fontsize=11,color=INK)
    ax.text(.35,.25,"Abstände und Richtungen schematisch; Bewegung vorgegeben.",ha="left",fontsize=8,color="#647784")

def draw(fig,p,mode,closed=True,drive=FREE,direction=APPROACH,show_fields=True,top_chart="Spannung"):
    fig.clear();fig.set_facecolor("white");t=p["t"];T=duration(p,mode);r=model(p,mode,t,closed,drive,direction)
    gs=fig.add_gridspec(1,2,left=.034,right=.98,bottom=.07,top=.93,width_ratios=[1,1.18],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.25,1.0],hspace=.20)
    ax=fig.add_subplot(lg[0])
    if mode==ROD:rod_diagram(ax,p,r,closed,drive)
    else:magnet_diagram(ax,p,r,closed,direction,show_fields)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Momentanwerte und Energiebilanz" if mode==ROD else "Momentanwerte und Lenz’sche Regel")
    tt,z=trace(p,mode,t,closed,drive,direction);_,full=trace(p,mode,T,closed,drive,direction)
    rows=[(r"$U_{\mathrm{ind}}$",adaptive(float(r["U"]))+" mV",PURPLE),(r"$I_{\mathrm{ind}}$",adaptive(float(r["I"]))+" mA",ORANGE),(r"$F_{\mathrm{mag}}$",adaptive(float(r["F"]))+" mN",RED),(r"$v$",adaptive(float(r["v"]))+" m/s",GREEN)]
    if mode==ROD:
        rows.extend([(r"$E_{\mathrm{kin}}$",adaptive(float(r["Ek"]))+" mJ",GREEN),(r"$Q$ (Joule-Wärme)",adaptive(float(r["Q"]))+" mJ",ORANGE),(r"$W_{\mathrm{ext}}$",adaptive(float(r["W"]))+" mJ",INK)])
    else:rows.extend([(r"$B_{\mathrm{ind}}$ (Spulenmitte)",adaptive(float(r["Bind"]))+" mT",GREEN),(r"$\mathrm{d}\Phi/\mathrm{d}t$",adaptive(float(r["dphi"]))+" mWb/s",BLUE),(r"$P_R$",adaptive(float(r["P"]))+" mW",ORANGE)])
    for i,(label,val,c) in enumerate(rows):
        yy=.94-i*.095;info.text(.02,yy,label,va="center",fontsize=9.5,color=c);info.text(.98,yy,val,va="center",ha="right",fontsize=9.5,color=c);info.axhline(yy-.046,xmin=.02,xmax=.98,color="#e1e7eb",lw=.75)
    info.text(.02,.18,(r"$U_{\mathrm{ind}}=-\frac{\mathrm{d}\Phi}{\mathrm{d}t},\quad I_{\mathrm{ind}}=\frac{U_{\mathrm{ind}}}{R}$" if closed else r"$U_{\mathrm{ind}}=-\frac{\mathrm{d}\Phi}{\mathrm{d}t}$") if mode==ROD else r"$U_{\mathrm{ind}}=-n\,\frac{\mathrm{d}\Phi}{\mathrm{d}t}$",fontsize=12,color=INK)
    if not closed:info.text(.02,.07,r"Offener Stromkreis: $I_{\mathrm{ind}}=0$",color=INK,fontsize=10)
    elif mode==ROD:info.text(.02,.07,r"$E_{\mathrm{kin}}+Q=E_{\mathrm{kin},0}+W_{\mathrm{ext}}$",color=INK,fontsize=11)
    else:info.text(.02,.07,r"$F_{\mathrm{mag}}\,v=-RI_{\mathrm{ind}}^{\,2}$",color=INK,fontsize=11)
    rg=gs[1].subgridspec(3,1,hspace=.66);axes=[]
    def chart(ax,key,label,heading,c):
        title(ax,heading);ax.plot(tt,z[key],color=c,lw=2)
        hi=max(.01,float(np.max(np.abs(full[key]))))
        if key=="v" and np.min(full[key])>=0:ax.set_ylim(-.03*hi,1.15*hi)
        else:ax.set_ylim(-1.16*hi,1.16*hi)
        ax.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=label);ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8)
        ax.spines[["top","right"]].set_visible(False);ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(4))
        f=FuncFormatter(lambda v,pos:adaptive(v));ax.xaxis.set_major_formatter(f);ax.yaxis.set_major_formatter(f);ax.tick_params(labelsize=8);ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
        ax.axvline(t,color=PURPLE,ls=":",lw=1.1);ax.plot(t,float(r[key]),"o",color=PURPLE,ms=5,zorder=5,clip_on=False);axes.append(ax)
    if top_chart=="Geschwindigkeit":chart(fig.add_subplot(rg[0]),"v",r"$v$ / (m/s)","Geschwindigkeit",GREEN)
    else:chart(fig.add_subplot(rg[0]),"U",r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung",PURPLE)
    chart(fig.add_subplot(rg[1]),"I",r"$I_{\mathrm{ind}}$ / mA","Induktionsstrom",ORANGE)
    chart(fig.add_subplot(rg[2]),"F",r"$F_{\mathrm{mag}}$ / mN","Magnetische Kraft",RED)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Lenz’sche Regel");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Lenz’sche Regel",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Induktionsstrom, magnetische Gegenwirkung und Energieübertragung").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();mode=tk.StringVar(value=ROD);drive=tk.StringVar(value=FREE);direction=tk.StringVar(value=APPROACH);pol=tk.StringVar(value="Nordpol zur Spule");closed=tk.BooleanVar(value=True);show_fields=tk.BooleanVar(value=True);top_chart=tk.StringVar(value="Spannung");speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None
    def total():return duration(p,mode.get())
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get(),closed.get(),drive.get(),direction.get(),show_fields.get(),top_chart.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def limits(key):
        if key=="t":return (0.,total())
        a=next(x for x in PARAMS if x[0]==key);return a[3],a[4]
    def digits(key):return 3 if key=="t" else next(x[-1] for x in PARAMS if x[0]==key)
    def sync(keys):
        nonlocal updating
        updating=True
        for key in keys:
            fr,scale,sv,ent=controls[key];lo,hi=limits(key);scale.configure(from_=lo,to=hi);scale.set(p[key]);sv.set(fmt(p[key],digits(key)))
        updating=False
    def set_time(val):
        p["t"]=max(0.,min(total(),val));sync(("t",));schedule()
    def change(key,value,from_scale=False):
        if updating:return
        stop()
        if key=="t":set_time(value);return
        a=next(x for x in PARAMS if x[0]==key);lo,hi,step=a[3:6]
        if from_scale:value=round(value/step)*step
        if key=="n":value=round(value)
        value=max(lo,min(hi,value))
        if p[key]!=value:p[key]=value;p["t"]=0.
        sync((key,"t"));schedule()
    def add_control(parent,key,label,unit=""):
        lo,hi=limits(key);frame=ttk.Frame(parent);frame.pack(fill="x",pady=(2,2))
        top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[key],digits(key)));ent=ttk.Entry(top,textvariable=sv,width=8,justify="right");ent.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[key]=(frame,scale,sv,ent)
        scale.set(p[key]);scale.configure(command=lambda val:change(key,float(val),True))
        def confirm(e=None):
            low,high=limits(key)
            try:val=float(sv.get().strip().replace(",",".")) 
            except ValueError:val=float("nan")
            if not math.isfinite(val) or not low-.0005<=val<=high+.0005:sv.set(fmt(p[key],digits(key)));return
            if abs(val-p[key])>.0005:change(key,val)
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    def add_param(parent,key,desc):
        ttk.Label(parent,text=desc).pack(anchor="w",pady=(2,0))
        a=next(x for x in PARAMS if x[0]==key);add_control(parent,key,a[1],a[2])
    ttk.Label(panel,text="Versuchsanordnung",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,3))
    combo=ttk.Combobox(panel,textvariable=mode,values=(ROD,MAGNET),state="readonly");combo.pack(fill="x");combo.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Checkbutton(panel,text="Stromkreis geschlossen",variable=closed,command=lambda:changed()).pack(anchor="w",pady=4)
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Messung und Wiedergabe",font=("Arial",11,"bold")).pack(anchor="w")
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=(4,4))
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    add_control(panel,"t","t","s")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    ttk.Label(panel,text="Oberes Diagramm").pack(anchor="w",pady=(4,0))
    box=ttk.Combobox(panel,textvariable=top_chart,values=("Spannung","Geschwindigkeit"),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:schedule())
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Stromkreis",font=("Arial",11,"bold")).pack(anchor="w")
    add_param(panel,"R","Gesamtwiderstand")
    settings=ttk.Frame(panel);settings.pack(fill="x")
    rod_frame=ttk.Frame(settings)
    ttk.Separator(rod_frame).pack(fill="x",pady=6);ttk.Label(rod_frame,text="Leiterstab",font=("Arial",11,"bold")).pack(anchor="w")
    box=ttk.Combobox(rod_frame,textvariable=drive,values=(FREE,DRIVEN),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    for k,d in (("B","Flussdichte (positiv: in die Ebene)"),("l","Stablänge"),("mass","Stabmasse"),("v0","Anfangsgeschwindigkeit"),("T","Versuchsdauer")):add_param(rod_frame,k,d)
    mag_frame=ttk.Frame(settings)
    ttk.Separator(mag_frame).pack(fill="x",pady=6);ttk.Label(mag_frame,text="Stabmagnet und Spule",font=("Arial",11,"bold")).pack(anchor="w")
    box=ttk.Combobox(mag_frame,textvariable=direction,values=(APPROACH,RETREAT),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    box=ttk.Combobox(mag_frame,textvariable=pol,values=("Nordpol zur Spule","Südpol zur Spule"),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Checkbutton(mag_frame,text="Magnetfeldrichtungen anzeigen",variable=show_fields,command=schedule).pack(anchor="w",pady=3)
    for k,d in (("r","Spulenradius"),("n","Windungszahl"),("lm","Magnetlänge"),("moment","Magnetisches Dipolmoment"),("far","Größter Magnetabstand"),("near","Kleinster Magnetabstand"),("v","Betrag der Geschwindigkeit")):add_param(mag_frame,k,d)
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Zeitmarke im Diagramm anklicken oder ziehen. Geänderte Versuchsbedingungen starten eine neue Messung.",wraplength=275,foreground="#647784").pack(anchor="w",pady=4)
    def stop():
        nonlocal playing,timer
        playing=False;play.configure(text="Start")
        if timer is not None:root.after_cancel(timer);timer=None
    def rewind():stop();set_time(0.)
    def tick():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();t=p["t"]+(now-last)*float(speed.get().replace(",","."));last=now;set_time(t)
        if t>=total():stop()
        else:timer=root.after(35,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if p["t"]>=total()-1e-8:set_time(0.)
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(35,tick)
    def wave_ui():
        rod_frame.pack_forget();mag_frame.pack_forget();(rod_frame if mode.get()==ROD else mag_frame).pack(fill="x")
        _,scale,_,ent=controls["R"];state="normal" if closed.get() else "disabled";scale.configure(state=state);ent.configure(state=state)
    def changed():
        stop();p["pol"]=1 if pol.get()=="Nordpol zur Spule" else -1;wave_ui();set_time(0.)
    def reset():
        stop();p.update(DEFAULTS);mode.set(ROD);drive.set(FREE);direction.set(APPROACH);pol.set("Nordpol zur Spule");closed.set(True);show_fields.set(True);top_chart.set("Spannung");speed.set("1,0")
        sync(controls);wave_ui();schedule()
    def press(e):
        nonlocal drag
        if e.inaxes in axes and e.xdata is not None:stop();drag=True;set_time(e.xdata)
    def move(e):
        if drag and e.inaxes in axes and e.xdata is not None:set_time(e.xdata)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    wave_ui();sync(controls);refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_open(self):
        for mode in (ROD,MAGNET):
            p=DEFAULTS.copy();r=model(p,mode,np.linspace(0,duration(p,mode),10),False)
            np.testing.assert_array_equal(r["I"],0.);np.testing.assert_array_equal(r["F"],0.);self.assertGreater(np.max(np.abs(r["U"])),0.)
        np.testing.assert_array_equal(rod(p,[0.,2.],False,FREE)["v"],p["v0"])
    def test_braking(self):
        p=DEFAULTS.copy();r=rod(p,[0.,1.,3.],True,FREE)
        self.assertTrue(np.all(np.diff(r["v"])<0));self.assertTrue(np.all(r["F"]<0))
        r=rod(dict(p,v0=-1.),[0.,1.,3.],True,FREE);self.assertTrue(np.all(r["F"]>0))
    def test_rod_sign_and_scaling(self):
        p=DEFAULTS.copy();r=rod(p,0.,True,DRIVEN);q=rod(dict(p,B=-p["B"]),0.,True,DRIVEN)
        self.assertAlmostEqual(q["U"],-r["U"]);self.assertAlmostEqual(q["I"],-r["I"]);self.assertAlmostEqual(q["F"],r["F"])
        self.assertAlmostEqual(r["U"],p["B"]*p["l"]*.01*p["v0"]);self.assertAlmostEqual(r["F"],-p["B"]*.001*p["l"]*.01*r["I"])
    def test_energy(self):
        p=DEFAULTS.copy();t=np.linspace(0,p["T"],101)
        for drive in (FREE,DRIVEN):
            r=rod(p,t,True,drive)
            np.testing.assert_allclose(r["Ek"]+r["Q"],r["Ek"][0]+r["W"],atol=1e-12)
            np.testing.assert_allclose(r["F"]*r["v"],-r["P"],atol=1e-12)
    def test_magnet_signs(self):
        p=DEFAULTS.copy();T=duration(p,MAGNET)
        for d in (APPROACH,RETREAT):
            a=magnet(p,T/2,True,d);b=magnet(dict(p,pol=-1),T/2,True,d)
            self.assertLess(float(a["F"]*a["v"]),0.);self.assertAlmostEqual(b["U"],-a["U"]);self.assertAlmostEqual(b["Bind"],-a["Bind"]);self.assertAlmostEqual(b["F"],a["F"])
        a=magnet(p,T/2,True,APPROACH);b=magnet(p,T/2,True,RETREAT)
        self.assertAlmostEqual(a["U"],-b["U"]);self.assertLess(a["Bind"],0.);self.assertGreater(b["Bind"],0.)
    def test_faraday(self):
        p=DEFAULTS.copy();T=duration(p,MAGNET);t=.4*T;h=1e-6
        for direction in (APPROACH,RETREAT):
            for pol in (1,-1):
                q=dict(p,pol=pol);a=magnet(q,t,True,direction);b=magnet(q,t+h,True,direction);c=magnet(q,t-h,True,direction)
                self.assertAlmostEqual(a["U"],-p["n"]*(b["phi"]-c["phi"])/(2*h),places=6)
                self.assertAlmostEqual(a["F"]*a["v"],-a["P"],places=9)
    def test_progressive(self):
        p=DEFAULTS.copy()
        for mode in (ROD,MAGNET):
            for t in (0.,duration(p,mode)*.4,duration(p,mode)):
                ts,z=trace(p,mode,t,True,FREE,APPROACH);self.assertTrue(np.all(ts<=t));self.assertAlmostEqual(ts[-1],t);self.assertAlmostEqual(z["I"][-1],model(p,mode,t)["I"])
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7.5));c=FigureCanvasAgg(f);p=DEFAULTS.copy()
        for mode in (ROD,MAGNET):
            for closed in (False,True):
                for direction in (APPROACH,RETREAT):
                    p["t"]=duration(p,mode)*.6;draw(f,p,mode,closed,FREE,direction);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

#!/usr/bin/env python3
"""Kursstufe, 3.10: Sperrkreis und Parallelresonanz.
Python 3, NumPy, Matplotlib, Tkinter. --test prüft Modell und Diagramme.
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
REAL="Lampenversuch (real)"; IDEAL="Idealer Lampenversuch"
DEFAULT=dict(U=6.,f=200.,R1=30.,RB=10.,RL=5.,C=5.,L=44.,N=2.,t=0.)
PARAMS=[
 ("U","Û","V","Scheitelspannung der Quelle",0.,24.,.1,2),
 ("f","f","Hz","Frequenz",10.,2000.,1.,1),
 ("R1","","Ω","Widerstand der Lampe 1",5.,200.,1.,1),
 ("RB","","Ω","Widerstand je Zweiglampe",1.,50.,1.,1),
 ("RL","","Ω","Wicklungswiderstand der Spule",0.,50.,1.,1),
 ("C","C","µF","Kapazität",1.,100.,1.,1),
 ("L","L","mH","Induktivität",10.,500.,1.,1),
 ("N","N","","Anzahl der Perioden",1.,4.,1.,0)]
def num(x,d=2):
    if np.isinf(x):return "∞"
    if np.isnan(x):return "–"
    if abs(x)<1e-10:return "0"
    digits=max(d,min(8,2-int(math.floor(math.log10(abs(x))))))
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".",",") if digits else f"{x:.0f}"
def fmt(x,d):return f"{x:.{d}f}".replace(".",",")
def resonance(p):return 1/(2*math.pi*math.sqrt(p["L"]*1e-3*p["C"]*1e-6))
def frequency_model(p,f,ideal=False):
    w=2*np.pi*np.asarray(f,dtype=float);xl=w*p["L"]*1e-3;xc=1/(w*p["C"]*1e-6)
    rb=0. if ideal else p["RB"];rl=0. if ideal else p["RL"]
    yc=1/(rb-1j*xc);yl=1/(rb+rl+1j*xl);y=yc+yl
    if ideal:y=np.where(np.abs(y)<1e-12,0j,y)
    den=1+p["R1"]*y;up=p["U"]/den
    ic=up*yc;il=up*yl;it=up*y
    z=np.divide(np.abs(den),np.abs(y),out=np.full(np.shape(y),np.inf),where=np.abs(y)>0)
    return dict(y=y,Up=up,Ic=ic,Il=il,It=it,Z=z,ic=np.abs(ic),il=np.abs(il),it=np.abs(it),P1=np.abs(it)**2*p["R1"]/2,
                P2=np.abs(ic)**2*rb/2,P3=np.abs(il)**2*rb/2,xc=xc,xl=xl)
def stop_frequency(p,ideal):
    if ideal:return resonance(p)
    # Maximum input impedance = minimum total current (independent of source amplitude).
    fs=np.geomspace(10.,2000.,700);z=frequency_model(p,fs,False)["Z"];k=int(np.argmax(z))
    if k==0 or k==len(fs)-1:return None
    a,b=fs[k-1],fs[k+1]
    # Local golden-section search, bracketed by the sampled global maximum.
    g=(math.sqrt(5)-1)/2;c=b-g*(b-a);d=a+g*(b-a)
    for _ in range(35):
        if frequency_model(p,c,False)["Z"]<frequency_model(p,d,False)["Z"]:a=c;c=d;d=a+g*(b-a)
        else:b=d;d=c;c=b-g*(b-a)
    return (a+b)/2
def model(p,t,ideal=False):
    m=frequency_model(p,p["f"],ideal);w=2*math.pi*p["f"];a=np.exp(1j*w*np.asarray(t,dtype=float))
    m.update(omega=w,T=1/p["f"],f0=resonance(p),U=p["U"]*np.imag(a),
             I=np.imag(m["It"]*a),IC=np.imag(m["Ic"]*a),IL=np.imag(m["Il"]*a))
    return m
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=7)
def line(ax,a,b,c=INK,lw=2,**kw):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=INK,lw=2,**kw):
    if math.hypot(b[0]-a[0],b[1]-a[1])<1e-10:return
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,color=c,lw=lw,**kw))
def lamp_signals(p,m,ideal):
    # Real: mean lamp power. Ideal: virtual, lossless current indicators.
    # Common reference stays constant when only the frequency changes.
    sweep=frequency_model(p,np.geomspace(10.,2000.,500),ideal)
    keys=("it","ic","il") if ideal else ("P1","P2","P3")
    signal=[float(m[k])**2 if ideal else float(m[k]) for k in keys]
    ref=max(float(np.max(sweep[k]))**2 if ideal else float(np.max(sweep[k])) for k in keys)
    return signal,ref

def lamp(ax,x,y,power,ref,label):
    frac=min(1.,max(0.,power/ref))**.35 if ref>0 else 0.
    if frac>1e-5:
        for radius,alpha in ((.53,.18),(.45,.44),(.38,.72)):
            ax.add_patch(Circle((x,y),radius,fc="#ffc52c",ec="none",alpha=alpha*frac,zorder=1))
        for angle in np.linspace(np.pi/4,2*np.pi+np.pi/4,4,endpoint=False):
            u,v=np.cos(angle),np.sin(angle)
            line(ax,(x+.43*u,y+.43*v),(x+(.43+.12*frac)*u,y+(.43+.12*frac)*v),
                 "#e7a400",1.3,alpha=frac,zorder=2)
        mix=min(1.,frac*1.65)
        shade=tuple(a+(b-a)*mix for a,b in zip((.35,.39,.42),(1.,.79,.08)))
        cross=INK
    else:
        shade="#626b73";cross="#e1e6e9"
        ax.text(x,y-.39,"aus",ha="center",va="top",fontsize=8,color=GREY)
    ax.add_patch(Circle((x,y),.32,fc=shade,ec=INK,lw=1.6,zorder=3))
    line(ax,(x-.21,y-.21),(x+.21,y+.21),cross,1.5,zorder=4)
    line(ax,(x-.21,y+.21),(x+.21,y-.21),cross,1.5,zorder=4)
    ax.text(x,y+.43,label,ha="center",va="bottom",fontsize=10,color=INK)
def circuit(ax,p,m,ideal):
    title(ax,"Sperrkreis");ax.set(xlim=(0,8.2),ylim=(0,4.7),aspect="equal");ax.axis("off")
    left,bus1,bus2,right=.62,2.65,7.15,7.85;yt,yb,ret=3.65,1.98,.54;mid=(yt+yb)/2
    signals,pmax=lamp_signals(p,m,ideal)
    # Common supply lead, lamp 1 and two separate horizontal branches.
    line(ax,(left,mid),(1.05,mid));line(ax,(1.69,mid),(bus1,mid));lamp(ax,1.37,mid,signals[0],pmax,r"$\mathrm{L}_1$")
    line(ax,(bus1,yb),(bus1,yt));line(ax,(bus2,yb),(bus2,yt))
    for yy,index,label in [(yt,1,r"$\mathrm{L}_2$"),(yb,2,r"$\mathrm{L}_3$")]:
        line(ax,(bus1,yy),(3.48,yy));line(ax,(4.12,yy),(4.85,yy))
        lamp(ax,3.8,yy,signals[index],pmax,label)
    # Capacitor and coil in their respective branches, no crossing wires.
    cc=5.43
    line(ax,(4.85,yt),(cc-.13,yt));line(ax,(cc-.13,yt-.39),(cc-.13,yt+.39),lw=2.2);line(ax,(cc+.13,yt-.39),(cc+.13,yt+.39),lw=2.2);line(ax,(cc+.13,yt),(bus2,yt))
    ax.text(cc,yt+.50,r"$C$ = "+num(p["C"])+" µF",ha="center",va="bottom",fontsize=9,color=ORANGE)
    ll=5.43;line(ax,(4.85,yb),(ll-.48,yb))
    for n in range(4):
        q=np.linspace(0,np.pi,35);ax.plot(ll-.48+(n+q/np.pi)*.24,yb+.20*np.sin(q),color=INK,lw=1.7)
    line(ax,(ll+.48,yb),(bus2,yb));ax.text(ll,yb+.40,r"$L$ = "+num(p["L"])+" mH",ha="center",fontsize=9,color=PURPLE)
    if not ideal:ax.text(ll,yb-.38,r"$R_\mathrm{L}$ = "+num(p["RL"])+" Ω",ha="center",fontsize=9,color=GREY)
    line(ax,(bus2,mid),(right,mid));line(ax,(right,mid),(right,ret));line(ax,(left,mid),(left,ret))
    sx=4.2;line(ax,(left,ret),(sx-.34,ret));line(ax,(sx+.34,ret),(right,ret))
    ax.add_patch(Circle((sx,ret),.34,ec=INK,fc="white",lw=1.7))
    q=np.linspace(-np.pi,np.pi,60);ax.plot(sx+.072*q,ret+.12*np.sin(q),color=BLUE,lw=1.5)
    ax.text(sx+.57,ret-.34,r"$U(t)$",color=BLUE,fontsize=9,va="center")
    for x,y in [(bus1,mid),(bus2,mid)]:ax.plot(x,y,"o",color=INK,ms=4)
    for x,y,i,col,lab in [(2.17,mid,m["I"],RED,r"$I$"),(6.6,yt,m["IC"],ORANGE,r"$I_\mathrm{C}$"),(6.6,yb,m["IL"],PURPLE,r"$I_\mathrm{L}$")]:
        if abs(i)>1e-10:
            dx=.23 if i>0 else -.23;arrow(ax,(x-dx,y),(x+dx,y),col,2)
        ax.text(x,y+.19,lab,color=col,ha="center",va="bottom",fontsize=9)
def phasors(ax,p,m):
    title(ax,"Stromzeiger")
    # Reference: voltage across the parallel network, not the source voltage.
    rot=np.exp(-1j*np.angle(m["Up"])) if p["U"]>0 else 1
    zc=m["Ic"]*rot;zl=m["Il"]*rot;zt=m["It"]*rot
    scale=max(abs(zc),abs(zl),abs(zt),1e-12)
    zc,zl,zt=[z/scale for z in (zc,zl,zt)]
    ax.set(xlim=(-.48,1.55),ylim=(-1.12,1.12),aspect="equal");ax.axis("off")
    line(ax,(-.17,0),(1.44,0),GREY,.8,ls=":");line(ax,(0,-1.03),(0,1.03),GREY,.8,ls=":")
    ax.text(1.43,.04,r"$U_\parallel$-Richtung",color=BLUE,ha="right",va="bottom",fontsize=9)
    coord=lambda z:(z.real,z.imag)
    if p["U"]>0:
        arrow(ax,(0,0),coord(zt),RED,3,zorder=3)
        arrow(ax,(0,0),coord(zc),ORANGE,2,zorder=4);arrow(ax,(0,0),coord(zl),PURPLE,2,zorder=4)
        line(ax,coord(zc),coord(zt),GREY,1,ls="--");line(ax,coord(zl),coord(zt),GREY,1,ls="--")
        if abs(zt)<1e-9:ax.plot(0,0,"o",color=RED,ms=5,zorder=6)
    for x,lab,col in [(.05,r"$\hat I$",RED),(.37,r"$\hat I_\mathrm{C}$",ORANGE),(.70,r"$\hat I_\mathrm{L}$",PURPLE)]:
        ax.text(x,-.045,lab,transform=ax.transAxes,color=col,ha="left",va="top",fontsize=11)
def rows(ax,p,m,ideal,show,fs):
    title(ax,"Messwerte");ax.axis("off")
    vals=[(r"$\hat I$",num(m["it"]*1000)+" mA",RED),(r"$\hat I_\mathrm{C}$",num(m["ic"]*1000)+" mA",ORANGE),
          (r"$\hat I_\mathrm{L}$",num(m["il"]*1000)+" mA",PURPLE),(r"$\hat U_\parallel$",num(abs(m["Up"]))+" V",BLUE),
          (r"$Z$",num(float(m["Z"]))+" Ω",INK),(r"$P_1$",num(m["P1"])+" W",INK)]
    if not ideal:vals.extend([(r"$P_2$",num(m["P2"])+" W",ORANGE),(r"$P_3$",num(m["P3"])+" W",PURPLE)])
    if show:
        vals.append((r"$f_0$",num(m["f0"])+" Hz",BLUE))
        if not ideal:vals.append((r"$f_\mathrm{S}$",num(fs)+" Hz" if fs is not None else "kein inneres Maximum",BLUE))
    step=.078 if show else .096
    for n,(label,value,c) in enumerate(vals):
        y=.97-n*step;ax.text(.01,y,label,color=c,fontsize=10,va="center");ax.text(.99,y,value,color=c,fontsize=10,ha="right",va="center")
        ax.axhline(y-step/2,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
    if show:
        ax.text(.01,.12,r"$\vec I=\vec I_\mathrm{C}+\vec I_\mathrm{L}$",fontsize=11,color=INK,va="center")
        ax.text(.01,.005,r"$f_0=\dfrac{1}{2\pi\,\sqrt{L\,C}}$",fontsize=11,color=BLUE,va="center")
    elif ideal:ax.text(.01,.22,"Ideale Leuchtanzeigen ohne Zweigverluste.",fontsize=9,color=GREY,va="center")
    else:ax.text(.01,.07,"Helligkeit schematisch aus mittlerer Lampenleistung.",fontsize=9,color=GREY,va="center")
def axes_style(ax):
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(labelsize=9);ax.xaxis.set_major_locator(MaxNLocator(7));ax.yaxis.set_major_locator(MaxNLocator(5))
    form=FuncFormatter(lambda x,pos:num(x));ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form)
def timeplot(ax,p,m,ideal):
    title(ax,"Stromstärken im Zeitverlauf");end=p["N"]/p["f"];t=p["t"];ts=np.linspace(0,t,max(2,int(700*t/end)+2));d=model(p,ts,ideal)
    peak=max(m["ic"],m["il"],m["it"],.001)*1000
    ax.set(xlim=(0,end*1000),ylim=(-1.25*peak,1.25*peak),xlabel=r"$t$ / ms",ylabel=r"$I$ / mA");axes_style(ax)
    for key,c,lab,ls,lw in [("I",RED,r"$I(t)$","-",2.5),("IC",ORANGE,r"$I_\mathrm{C}(t)$","--",1.9),("IL",PURPLE,r"$I_\mathrm{L}(t)$",":",2)]:
        ax.plot(ts*1000,d[key]*1000,c=c,lw=lw,ls=ls,label=lab);ax.plot(t*1000,m[key]*1000,"o",c=c,ms=4)
    ax.axvline(t*1000,color=GREY,ls=":",lw=1);ax.legend(loc="upper right",fontsize=8,ncol=3,framealpha=.95)
def freq_bounds(p,wide):
    if wide:return 10.,2000.
    f0=resonance(p);return max(10.,min(f0/3,p["f"]*.9)),min(2000.,max(f0*3,p["f"]*1.1))
def frequencyplots(zax,iax,p,m,ideal,show,wide,fs):
    lo,hi=freq_bounds(p,wide);ff=np.unique(np.r_[np.linspace(lo,hi,1100),m["f0"],p["f"],fs if fs is not None else p["f"]]);ff=ff[(ff>=lo)&(ff<=hi)]
    d=frequency_model(p,ff,ideal)
    title(zax,"Scheinwiderstand");title(iax,"Scheitelstromstärken – Frequenzgang")
    for a in (zax,iax):
        a.set(xlim=(lo,hi),xlabel=r"$f$ / Hz");axes_style(a)
        a.axvline(p["f"],color=GREY,ls=":",lw=1)
        if show and fs is not None and lo<=fs<=hi:a.axvline(fs,color=BLUE,ls="--",lw=1,alpha=.7)
    zax.set_ylabel(r"$Z$ / Ω")
    if ideal:
        # Keep the asymptote visible without connecting its sides or inventing infinity.
        finite=d["Z"][np.isfinite(d["Z"])]
        cap=max(3*p["R1"],float(np.quantile(finite,.92))*1.12)
        zax.set_ylim(0,cap)
        zax.plot(ff,np.where(d["Z"]<=cap,d["Z"],np.nan),color=BLUE,lw=2)
        if m["Z"]<=cap:zax.plot(p["f"],m["Z"],"o",c=BLUE,ms=5)
        else:
            zax.plot(p["f"],cap*.96,marker="^",c=BLUE,ms=6);zax.text(p["f"],cap*.84,"∞" if np.isinf(m["Z"]) else "außerhalb",ha="center",color=BLUE,fontsize=9)
        zax.text(.99,.97,r"$Z\to\infty$" if show else "Spitze außerhalb der Skala",transform=zax.transAxes,ha="right",va="top",color=GREY,fontsize=9)
    else:
        zax.set_ylim(0,max(float(np.max(d["Z"]))*1.12,1.))
        zax.plot(ff,d["Z"],color=BLUE,lw=2);zax.plot(p["f"],m["Z"],"o",c=BLUE,ms=5)
    iax.set(ylabel=r"$\hat I$ / mA",ylim=(0,max(.1,1.2*1000*max(np.max(d["it"]),np.max(d["ic"]),np.max(d["il"])))))
    for key,c,lab,ls,lw in [("it",RED,r"$\hat I$","-",2.4),("ic",ORANGE,r"$\hat I_\mathrm{C}$","--",1.7),("il",PURPLE,r"$\hat I_\mathrm{L}$",":",2)]:
        iax.plot(ff,d[key]*1000,c=c,lw=lw,ls=ls,label=lab);iax.plot(p["f"],m[key]*1000,"o",c=c,ms=4)
    iax.legend(loc="upper center",fontsize=8,ncol=3,framealpha=.95)
def draw(fig,p,ideal=False,show=False,wide=False):
    fig.clear();fig.set_facecolor("white");m=model(p,p["t"],ideal);fs=stop_frequency(p,ideal) if show else None
    gs=fig.add_gridspec(1,2,left=.035,right=.94,top=.93,bottom=.10,wspace=.31,width_ratios=[.85,1.35])
    lg=gs[0].subgridspec(3,1,height_ratios=[1.05,.86,1.30],hspace=.29)
    circuit(fig.add_subplot(lg[0]),p,m,ideal);phasors(fig.add_subplot(lg[1]),p,m);rows(fig.add_subplot(lg[2]),p,m,ideal,show,fs)
    rg=gs[1].subgridspec(3,1,hspace=.59);a=fig.add_subplot(rg[0]);timeplot(a,p,m,ideal)
    z=fig.add_subplot(rg[1]);i=fig.add_subplot(rg[2]);frequencyplots(z,i,p,m,ideal,show,wide,fs)
    fig.text(.035,.973,"LC-Parallelschaltung mit Vorwiderstand",fontsize=12,color=INK,fontweight="bold")
    fig.text(.035,.015,("Idealversuch: Lampen als Stromanzeigen; Zweiglampen ohne Energieverlust." if ideal else "Stationärer Wechselstrom; gemeinsame Helligkeitsskala für 10–2000 Hz (schematisch, ohne Lampenkennlinie)."),fontsize=9,color=GREY)
    return a,z,i

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from PIL import Image,ImageTk
    root=tk.Tk();root.title("Physik · Sperrkreis und Parallelresonanz");root.geometry("1450x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    header=ttk.Frame(root,padding=(14,6));header.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(header,text="Sperrkreis und Parallelresonanz",font=("Arial",19,"bold")).pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    bg=ttk.Style().lookup("TFrame","background") or "#f0f0f0"
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=bg);sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));wid=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(wid,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.8),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();mode=tk.StringVar(value=REAL);show=tk.BooleanVar(value=False);wide=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=();playing=False;last=0.;timer=None;updating=False;drag=False
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get()==IDEAL,show.get(),wide.get());canvas.draw_idle()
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
    bg_rgb=tuple(c/65535 for c in root.winfo_rgb(bg));keep=[]
    def mathlabel(parent,tex):
        f=Figure(figsize=(.33,.24),dpi=100);f.patch.set_facecolor(bg_rgb)
        f.text(.06,.45,tex,fontsize=11,va="center");a=FigureCanvasAgg(f);a.draw()
        pic=ImageTk.PhotoImage(Image.fromarray(np.asarray(a.buffer_rgba()).copy()));keep.append(pic)
        ttk.Label(parent,image=pic).pack(side="left")
    def control(k,label,unit,desc):
        if desc:ttk.Label(panel,text=desc).pack(anchor="w")
        frame=ttk.Frame(panel);frame.pack(fill="x",pady=(1,3));top=ttk.Frame(frame);top.pack(fill="x")
        if k in ("R1","RB","RL"):mathlabel(top,{"R1":r"$R_1$","RB":r"$R_\mathrm{B}$","RL":r"$R_\mathrm{L}$"}[k])
        else:ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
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
        stop();p.update(DEFAULT);mode.set(REAL);show.set(False);wide.set(False);speed.set("1,0");sync(controls);schedule()
    section("Schaltungsmodell")
    combo=ttk.Combobox(panel,textvariable=mode,values=(REAL,IDEAL),state="readonly");combo.pack(fill="x")
    def change_mode(e=None):
        if mode.get()==IDEAL:change("f",resonance(p))
        reset_time()
    combo.bind("<<ComboboxSelected>>",change_mode)
    section("Messung und Wiedergabe")
    buttons=ttk.Frame(panel);buttons.pack(fill="x")
    play=ttk.Button(buttons,text="Start",command=toggle);play.pack(side="left",fill="x",expand=True)
    ttk.Button(buttons,text="Anfang",command=reset_time).pack(side="left",fill="x",expand=True)
    control("t","t","ms","Zeit")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    section("Darstellung")
    ttk.Checkbutton(panel,text="Formeln und Sperrfrequenz anzeigen",variable=show,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Gesamter Frequenzbereich (10–2000 Hz)",variable=wide,command=schedule).pack(anchor="w")
    section("Versuchsparameter")
    for k,label,unit,desc,*_ in PARAMS:control(k,label,unit,desc)
    ttk.Button(panel,text="Ideale Resonanzfrequenz einstellen",command=lambda:change("f",resonance(p))).pack(fill="x",pady=(5,0))
    def set_stop():
        fs=stop_frequency(p,mode.get()==IDEAL)
        if fs is not None:change("f",fs)
        else:
            from tkinter import messagebox
            messagebox.showinfo("Sperrfrequenz","Bei diesen Parametern hat der Scheinwiderstand im betrachteten Frequenzbereich kein inneres Maximum.")
    ttk.Button(panel,text="Sperrfrequenz einstellen",command=set_stop).pack(fill="x",pady=(3,0))
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=8)
    def locate(e):
        if not axes or e.xdata is None:return
        if e.inaxes==axes[0]:set_time(e.xdata/1000)
        elif e.inaxes in axes[1:]:change("f",e.xdata)
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in axes:stop();drag=True;locate(e)
    def motion(e):
        if drag and axes and e.inaxes==axes[0]:locate(e)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",motion);canvas.mpl_connect("button_release_event",release)
    root.protocol("WM_DELETE_WINDOW",lambda:(stop(),root.destroy()));refresh();root.mainloop()

class Tests(unittest.TestCase):
    def test_ideal(self):
        p=DEFAULT.copy();p["f"]=resonance(p);m=model(p,0,True)
        self.assertAlmostEqual(m["it"],0);self.assertTrue(np.isinf(m["Z"]))
        self.assertAlmostEqual(m["ic"],m["il"]);self.assertGreater(m["ic"],0);self.assertAlmostEqual(abs(m["Up"]),p["U"])
        self.assertAlmostEqual(abs(m["Ic"]+m["Il"]),0)
        self.assertAlmostEqual(m["P1"],0);self.assertAlmostEqual(m["P2"],0)
        signals,ref=lamp_signals(p,m,True)
        self.assertEqual(signals[0],0);self.assertGreater(signals[1],0)
        self.assertAlmostEqual(signals[1],signals[2]);self.assertGreater(ref,0)
    def test_real(self):
        p=DEFAULT.copy();fs=stop_frequency(p,False);self.assertIsNotNone(fs)
        z=frequency_model(p,fs,False);self.assertGreater(z["Z"],frequency_model(p,fs*.8,False)["Z"])
        self.assertGreater(z["Z"],frequency_model(p,fs*1.2,False)["Z"])
        self.assertGreater(z["it"],0)
        for f in (20,fs,1000):
            p["f"]=f;t=np.linspace(0,1/f,301);m=model(p,t,False)
            np.testing.assert_allclose(m["I"],m["IC"]+m["IL"],atol=1e-10)
            self.assertAlmostEqual(abs(m["Up"]+p["R1"]*m["It"]),p["U"])
            total_power=np.real(p["U"]*np.conjugate(m["It"]))/2
            self.assertAlmostEqual(total_power,m["P1"]+m["P2"]+m["P3"]+m["il"]**2*p["RL"]/2)
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,8),dpi=100);c=FigureCanvasAgg(fig);p=DEFAULT.copy()
        for ideal in (False,True):
            for f in (50,resonance(p),1200):
                p["f"]=f;p["t"]=1/f;draw(fig,p,ideal,True,False);c.draw()
        p["U"]=0;draw(fig,p,True,False,True);c.draw()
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


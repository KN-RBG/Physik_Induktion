#!/usr/bin/env python3
"""Kursstufe: Induktion durch Leiterbewegung (ideales Modell).
Start: python induktion_leiterbewegung.py
Selbsttest: python induktion_leiterbewegung.py --test
Benötigt Python 3, numpy, matplotlib, tkinter.
Ein- und Ausgabe: B in mT, d/b/w in cm, v in cm/s, U in mV, t in s.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; RED="#ba3b42"; ORANGE="#b97536"
PURPLE="#805ca4"; LIGHT="#e9f2f7"
ROD="Bewegter Leiter"; LOOP="Bewegte Leiterschleife"
GAP=12.0
ROD_TRAVEL=60.0  # cm; displayed span of the ideal measuring rails
DEFAULTS=dict(B=200.,d=30.,v=30.,n=10.,b=35.,w=80.,a=15.,t=0.,x_rod=0.)
PARAMS=[
 ("B","Flussdichte B / mT",-800.,800.,5.,0),
 ("d","Leiterlänge d / cm",5.,60.,1.,1),
 ("v","Geschwindigkeit v / (cm/s)",-100.,100.,1.,1),
 ("n","Windungszahl n",1.,100.,1.,0),
 ("b","Schleifenbreite b / cm",10.,80.,1.,1),
 ("w","Feldbreite w / cm",20.,120.,1.,1),
 ("a","Beschleunigung a / (cm/s²)",-50.,50.,.5,1),
]
PLOTS=("Geschwindigkeit v","Flussdichte B","Leiterlänge d")

def fmt(x,n=2):
    if abs(x)<0.5*10**(-n): x=0.
    return f"{x:.{n}f}".replace(".",",")
def adaptive(x,n=2):
    if x==0: return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(x))))))
    return fmt(x,digits).rstrip("0").rstrip(",") if digits else fmt(x,0)
def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def rod(B,d,v):
    # Positive B points into the image. Positive v points right along the rails.
    # B, v and the rod (oriented vertically) are mutually perpendicular.
    v=np.asarray(v)
    return dict(v=v,E=np.asarray(B)*v*1e-5,U=np.asarray(B)*np.asarray(d)*v*1e-4)

def rod_position(x,v,dt):
    # Motion along the stationary rails; dt is simulated time.
    return min(ROD_TRAVEL,max(0.,x+v*dt))


def travel_direction(v,a):
    return -1. if (v<0 or (v==0 and a<0)) else 1.

def duration(v,b,w,a=0.):
    L=w+b+2*GAP;u=abs(v);q=a*travel_direction(v,a)
    if q==0:return L/u if u>0 else 10.
    discriminant=u*u+2*q*L
    if discriminant>=0:
        return 2*L/(u+math.sqrt(discriminant))
    # Deceleration followed by reversal; stop on returning to the start.
    return -2*u/q

def loop(B,d,v,n,b,w,t,a=0.):
    t=np.asarray(t,dtype=float);T=duration(v,b,w,a)
    direction=travel_direction(v,a)
    if v!=0 or a!=0:
        x=(-GAP-b if direction>0 else w+GAP)+v*t+.5*a*t*t
    else:x=np.full_like(t,-b/2)
    velocity=v+a*t
    right=x+b
    overlap=np.maximum(0.,np.minimum(right,w)-np.maximum(x,0.))
    # Right-hand time derivative at sharp field boundaries.
    eps=1e-8
    inside_r=np.where(velocity>0,(right>=-eps)&(right<w-eps),(right>eps)&(right<=w+eps))
    inside_l=np.where(velocity>0,(x>=-eps)&(x<w-eps),(x>eps)&(x<=w+eps))
    dA=d*velocity*(inside_r.astype(float)-inside_l.astype(float))
    A=d*overlap # cm²
    # Phi uses normal INTO image; positive terminal convention is opposite
    # to the matching clockwise circulation. U = + n dPhi/dt (as in script 3.1).
    phi=B*A*1e-4  # mWb
    u=n*B*dA*1e-4  # mV
    return dict(T=T,x=x,A=A,phi=phi,U=u,dA=dA,v=velocity,inside_r=inside_r,inside_l=inside_l)

def event_times(v,b,w,a=0.):
    T=duration(v,b,w,a);u=abs(v);q=a*travel_direction(v,a)
    times=[0.,T]
    if v==0 and a==0:return times
    for z in (0.,b,w,w+b):
        dist=GAP+z
        if q==0:roots=[dist/u]
        else:
            disc=u*u+2*q*dist
            if disc<0:continue
            sq=math.sqrt(disc)
            roots=[2*dist/(u+sq)]
            if q<0:roots.append((-u-sq)/q)
        times.extend(x for x in roots if 0<x<T)
    if q<0 and 0<-u/q<T:times.append(-u/q)
    return sorted(set(times))

def visible_trace(B,d,v,n,b,w,t,a=0.):
    # Reveal only measured times. Sample each smooth segment and treat
    # ideal boundary jumps with duplicated timestamps and one-sided limits.
    T=duration(v,b,w,a);t=max(0.,min(T,float(t)))
    now=loop(B,d,v,n,b,w,t,a)
    if t==0:return np.array([0.]),np.array([float(now["A"])]),np.array([float(now["U"])])
    events=sorted(set([e for e in event_times(v,b,w,a) if e<t]+[t]))
    tt=[];areas=[];volts=[]
    for lo,hi in zip(events[:-1],events[1:]):
        if hi<=lo:continue
        samples=np.linspace(lo,hi,max(2,math.ceil(160*(hi-lo)/T)+1))
        m=loop(B,d,v,n,b,w,(lo+hi)/2,a)
        f=d*(float(m["inside_r"])-float(m["inside_l"]))
        tt.extend(samples)
        areas.extend(loop(B,d,v,n,b,w,samples,a)["A"])
        volts.extend(n*B*f*(v+a*samples)*1e-4)
    tt.append(t);areas.append(float(now["A"]));volts.append(float(now["U"]))
    return np.asarray(tt),np.asarray(areas),np.asarray(volts)


def arrow(ax,p,q,color=GREEN,lw=2,scale=13):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=color,zorder=6))
def field(ax,x0,x1,y0,y1,B,rows=5,cols=8):
    ax.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,facecolor=LIGHT,edgecolor="#9bbdce",lw=1,zorder=0))
    if B==0:return
    for x in np.linspace(x0+(x1-x0)*.05,x1-(x1-x0)*.05,cols):
        for y in np.linspace(y0+(y1-y0)*.08,y1-(y1-y0)*.08,rows):
            ax.text(x,y,"×" if B>0 else "·",color=BLUE,ha="center",va="center",fontsize=15 if B>0 else 21,alpha=.72,zorder=1)

def title(ax,s):
    ax.set_title(s,loc="left",fontweight="bold",fontsize=11,color=INK,pad=8)
def graph(ax,x,y,xlab,ylab,heading,color):
    title(ax,heading);ax.plot(x,y,color=color,lw=2)
    ax.set(xlabel=xlab,ylabel=ylab);ax.grid(color="#dce3e8",lw=.7)
    ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(4))
    f=FuncFormatter(lambda x,pos:adaptive(x))
    ax.xaxis.set_major_formatter(f);ax.yaxis.set_major_formatter(f);ax.tick_params(labelsize=8)
    ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
    if np.max(np.abs(y))<1e-12:ax.set_ylim(-1,1)

def rod_diagram(ax,p,r):
    ax.set(xlim=(0,12),ylim=(0,8),aspect="equal");ax.axis("off");title(ax,"Leiter im homogenen Magnetfeld")
    field(ax,.65,7.45,1.15,7.15,p["B"],5,6)
    # Stationary parallel rails; the metal rod slides with two ideal contacts.
    y0=4.15-max(.8,min(2.35,.055*p["d"])); y1=4.15+max(.8,min(2.35,.055*p["d"]))
    x=2.25+4.65*p.get("x_rod",0.)/ROD_TRAVEL
    for y in (y0,y1):
        ax.plot([.95,8.35],[y,y],color=INK,lw=2.5,zorder=3)
    ax.plot([8.35,8.35],[y1,4.15+.35],color=INK,lw=1.5,zorder=3)
    ax.plot([8.35,8.35],[y0,4.15-.35],color=INK,lw=1.5,zorder=3)
    ax.plot([x,x],[y0,y1],color=INK,lw=13,solid_capstyle="round",zorder=4)
    ax.plot([x,x],[y0,y1],color="#b4c0c6",lw=8,solid_capstyle="round",zorder=5)
    vp=float(r["v"]); U=float(r["U"])
    for y,lab,sign in [(y1,"A",1),(y0,"B",-1)]:
        ax.plot(x,y,"o",ms=5,color=INK,zorder=6)
        ax.text(x-.30,y+(0.23 if sign>0 else -.23),lab,ha="right",va="center",fontsize=10,color=INK,zorder=7)
        if abs(U)>1e-12:
            charge="+" if U*sign>0 else "−"
            ax.text(x+.27,y+(0.27 if sign>0 else -.27),charge,ha="left",va="center",fontsize=16,fontweight="bold",color=RED if charge=="+" else BLUE,zorder=8)
    ax.add_patch(Circle((8.35,4.15),.35,fc="white",ec=INK,lw=1.5,zorder=4));ax.text(8.35,4.15,"V",ha="center",va="center",color=INK,zorder=5)
    ax.text(8.8,4.15,r"$U_{\mathrm{ind}}$",va="center",fontsize=11,color=INK)
    if abs(vp)>1e-10:
        s=np.sign(vp);arrow(ax,(x,6.83),(x+1.25*s,6.83),GREEN)
        ax.text(x+.625*s,7.16,r"$v$",ha="center",color=GREEN,fontsize=11)
    else:ax.text(x,7.05,r"$v=0$",color=GREEN,ha="center")
    if abs(U)>1e-12:
        s=np.sign(U);length=min(1.1,.78*(y1-4.15))
        arrow(ax,(x-.65,4.15),(x-.65,4.15-length*s),RED)
        arrow(ax,(x-1.65,4.15),(x-1.65,4.15+length*s),ORANGE)
        ax.text(x-.81,4.15-.55*length*s,r"$\vec F_L$",color=RED,ha="right",va="center",fontsize=10)
        ax.text(x-1.80,4.15+.55*length*s,r"$\vec F_{\mathrm{el}}$",color=ORANGE,ha="right",va="center",fontsize=10)
        ax.text(x-1.15,4.15,"e⁻",ha="center",va="center",color=INK)
    ax.text(.65,.78,"B > 0: in die Ebene (×)    ·    B < 0: aus der Ebene (·)",fontsize=9,color=INK)
    ax.text(.65,.32,"Elektronenkräfte im Gleichgewicht; ruhende Messleitungen mit Gleitkontakten.",fontsize=8.5,color="#647784")

def loop_diagram(ax,p,r):
    B,d,v,b,w=p["B"],p["d"],float(r["v"]),p["b"],p["w"];x=float(r["x"])
    ymin=-.35*d-16; ymax=d+22
    ax.set(xlim=(-b-GAP-8,w+b+GAP+8),ylim=(ymin,ymax));ax.axis("off");title(ax,"Leiterschleife im begrenzten Magnetfeld")
    # Field taller than loop; schematic ideal sharp boundary.
    field(ax,0,w,-5,d+6,B,4,7)
    ax.axvline(0,ymin=.21,ymax=.84,color="#9bbdce",lw=.9,ls="--")
    ax.axvline(w,ymin=.21,ymax=.84,color="#9bbdce",lw=.9,ls="--")
    a=max(0,x);c=min(w,x+b)
    if b>0 and c>a:
        ax.add_patch(Rectangle((a,0),c-a,d,fc="#e6c875",ec="none",alpha=.48,zorder=2))
    # Open measurement circuit, gap in top branch with ideal voltmeter.
    mid=x+b/2;g=min(b*.14,4.0)
    ax.plot([mid-g,x,x,x+b,x+b,mid+g],[d,d,0,0,d,d],color=INK,lw=2.6,zorder=4)
    ax.plot([mid-g,mid+g],[d,d],"o",ms=3,color=INK,zorder=5)
    ax.plot([mid-g,mid-g],[d,d+9],color=INK,lw=1.3,zorder=4)
    ax.plot([mid+g,mid+g],[d,d+9],color=INK,lw=1.3,zorder=4)
    ax.plot([mid-g,mid+g],[d+9,d+9],color=INK,lw=1.3,zorder=4)
    ax.scatter([mid],[d+9],s=185,marker="o",facecolor="white",edgecolor=INK,linewidth=1.3,zorder=5)
    ax.text(mid,d+9,"V",ha="center",va="center",color=INK,zorder=6,fontsize=9)
    u=float(r["U"])
    if abs(u)>1e-10:
        ax.text(mid-g,d+3,"−" if u>0 else "+",ha="right",va="center",color=BLUE if u>0 else RED,fontsize=12,zorder=6)
        ax.text(mid+g,d+3,"+" if u>0 else "−",ha="left",va="center",color=RED if u>0 else BLUE,fontsize=12,zorder=6)
    if abs(v)>1e-12:
        s=np.sign(v);length=min(b*.45,16)*min(1.0,.35+abs(v)/100)
        arrow(ax,(mid-s*length/2,-8),(mid+s*length/2,-8),GREEN)
        ax.text(mid,-12,r"$\vec v$",color=GREEN,ha="center",va="center",fontsize=10)
    else:ax.text(mid,-8,r"$v=0$",color=GREEN,ha="center")
    ax.text((a+c)/2,d/2,r"$A_{\mathrm{S}}$" if c>a else "",color="#865b21",ha="center",va="center",fontsize=11,zorder=3)
    ax.text(w/2,d+15,r"$\vec B$"+"  "+"("+("×" if B>0 else "·" if B<0 else "0")+")",ha="center",va="center",color=BLUE)
    ax.text(.02,.015,"Gelb: vom Feld durchsetzte Fläche; Voltmeter ideal, kein Schleifenstrom.",transform=ax.transAxes,color="#647784",fontsize=8.5)

def draw(fig,p,mode,plot=PLOTS[0]):
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(1,2,left=.035,right=.975,bottom=.09,top=.93,width_ratios=[1.05,1],wspace=.24)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.6,1],hspace=.15)
    ax=fig.add_subplot(lg[0]);info=fig.add_subplot(lg[1]);info.axis("off")
    def table(lines):
        for i,(label,val) in enumerate(lines):
            y=.94-i*.14;info.text(.04,y,label,va="center",fontsize=10,color=INK)
            info.text(.96,y,val,va="center",ha="right",fontsize=10,color=INK)
            if i<len(lines)-1:info.axhline(y-.07,xmin=.03,xmax=.97,color="#e1e7eb",lw=.8)
    if mode==ROD:
        r=rod(p["B"],p["d"],p["v"]);rod_diagram(ax,p,r)
        table([(r"$v$",adaptive(float(r["v"]))+" cm/s"),(r"$E_y=-Bv$ (Pfeilrichtung)",adaptive(-float(r["E"]))+" V/m"),(r"$U_{\mathrm{ind}}=\varphi_A-\varphi_B$",adaptive(float(r["U"]))+" mV"),(r"$|F_L|=|F_{\mathrm{el}}|$",adaptive(abs(float(r["E"]))*1.602176634)+" · 10⁻¹⁹ N")])
        info.text(.04,.23,r"$|U_{\mathrm{ind}}|=|B|\, d\,|v|$",fontsize=14,color=INK)
        info.text(.04,.10,"Polung hängt von Bewegungs- und Feldrichtung ab.",fontsize=9,color="#647784")
        vals=[p["B"],p["d"],p["v"]];index=[2,0,1][PLOTS.index(plot)]
        limits=[(-800,800),(5,60),(-100,100)];xx=np.linspace(*limits[index],361);args=vals.copy();args[index]=xx
        yy=rod(*args)["U"];rg=gs[1].subgridspec(1,1);a=fig.add_subplot(rg[0])
        graph(a,xx,yy,[r"$B$ / mT",r"$d$ / cm",r"$v$ / (cm/s)"][index],r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung – Abhängigkeit",BLUE)
        a.axvline(vals[index],color=PURPLE,ls="--",lw=1.2);a.plot(vals[index],float(r["U"]),"o",ms=7,color=PURPLE,zorder=4)
        return []
    acc=p.get("a",0.) if p.get("accelerated",False) else 0.
    r=loop(p["B"],p["d"],p["v"],p["n"],p["b"],p["w"],p["t"],acc);loop_diagram(ax,p,r)
    dA=float(r["dA"]);A=float(r["A"])
    state="Fläche wächst" if dA>1e-8 else "Fläche nimmt ab" if dA < -1e-8 else "Fläche konstant"
    table([(r"$t$",adaptive(p["t"])+" s"),(r"$v(t)$",adaptive(float(r["v"]))+" cm/s"),(r"$A_{\mathrm{S}}$",adaptive(A)+" cm²"),(r"$\mathrm{d}A_{\mathrm{S}}/\mathrm{d}t$",adaptive(dA)+" cm²/s"),(r"$U_{\mathrm{ind}}$",adaptive(float(r["U"]))+" mV")])
    info.text(.04,.20,r"$U_{\mathrm{ind}}=nB\,\frac{\mathrm{d}A_{\mathrm{S}}}{\mathrm{d}t}$",fontsize=14,color=INK)
    info.text(.04,.065,state+" · Polung gemäß eingezeichnetem Voltmeter.",fontsize=9,color="#647784")
    T=float(r["T"]);tt,aa,uu=visible_trace(p["B"],p["d"],p["v"],p["n"],p["b"],p["w"],p["t"],acc)
    rg=gs[1].subgridspec(2,1,hspace=.46);axes=[]
    amax=p["d"]*min(p["b"],p["w"])
    umax=p["n"]*abs(p["B"])*p["d"]*max(abs(p["v"]),abs(p["v"]+acc*T))*1e-4
    for i,(y,key,unit,heading,c,lim) in enumerate([(aa,"A",r"$A_{\mathrm{S}}$ / cm²","Durchsetzte Fläche",ORANGE,(-.05*amax,1.12*amax)),(uu,"U",r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung",BLUE,(-max(1.,umax)*1.12,max(1.,umax)*1.12))]):
        a=fig.add_subplot(rg[i]);graph(a,tt,y,r"$t$ / s",unit,heading,c);a.set_xlim(0,T);a.set_ylim(*lim)
        a.axvline(p["t"],color=PURPLE,ls="--",lw=1.1);a.plot(p["t"],float(r[key]),"o",color=PURPLE,ms=5,clip_on=False,zorder=5)
        axes.append(a)
    axes[-1].fill_between(tt,0,uu,where=uu>=0,color=BLUE,alpha=.18,interpolate=True)
    axes[-1].fill_between(tt,0,uu,where=uu<=0,color=ORANGE,alpha=.18,interpolate=True)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Induktion durch Leiterbewegung")
    root.geometry("1370x850");root.minsize(1000,690)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Induktion durch Leiterbewegung",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Ladungstrennung am Leiter und Flächenänderung einer bewegten Leiterschleife.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=296,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")))
    sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(10.7,7),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root)
    canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();mode=tk.StringVar(value=ROD);plot=tk.StringVar(value=PLOTS[0])
    controls={};labels={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None
    status=tk.StringVar(value="");speed=tk.StringVar(value="1,0");motion=tk.StringVar(value="Gleichförmig")
    def acc():return p["a"] if p.get("accelerated",False) else 0.
    def total_time():return duration(p["v"],p["b"],p["w"],acc())
    def refresh():
        nonlocal pending,axes
        pending=None
        axes=draw(fig,p,mode.get(),plot.get());canvas.draw_idle()
        status.set("Feldrichtung: in die Ebene bei B > 0." if p["B"]>0 else "Feldrichtung: aus der Ebene bei B < 0." if p["B"]<0 else "Magnetfeld ausgeschaltet.")
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def set_time(t):
        nonlocal updating
        T=total_time()
        p["t"]=min(T,max(0.,float(t)))
        updating=True
        controls["t"][1].set(p["t"]);controls["t"][2].set(fmt(p["t"],3))
        updating=False;schedule()
    def set_rod_pos(x):
        nonlocal updating
        p["x_rod"]=min(ROD_TRAVEL,max(0.,float(x)))
        updating=True
        controls["x_rod"][1].set(p["x_rod"]);controls["x_rod"][2].set(fmt(p["x_rod"],1))
        updating=False;schedule()
    def change(key,value,from_scale=False):
        nonlocal updating
        if updating:return
        if key=="t":
            stop();set_time(value);return
        if key=="x_rod":
            set_rod_pos(value);return
        lo,hi,step,digits=next((x[2:] for x in PARAMS if x[0]==key))
        value=float(value)
        if from_scale:value=round(value/step)*step
        if key=="n":value=round(value)
        previous=p[key];p[key]=max(lo,min(hi,value))
        updating=True
        controls[key][1].set(p[key]);controls[key][2].set(fmt(p[key],digits))
        updating=False
        if p[key]!=previous and key in ("B","d","v","n","b","w","a"):
            # A changed experiment starts a fresh trace, not a rescaled old trace.
            if mode.get()==LOOP:stop()
            updating=True
            controls["t"][1].configure(to=total_time())
            updating=False
            set_time(0.)
        schedule()
    def add_control(parent,key,label,lo,hi,step,digits):
        frame=ttk.Frame(parent);frame.pack(fill="x",pady=(4,4))
        top=ttk.Frame(frame);top.pack(fill="x")
        labels[key]=ttk.Label(top,text=label,font=("Arial",10,"italic"));labels[key].pack(side="left")
        sv=tk.StringVar(value=fmt(p[key],digits))
        ent=ttk.Entry(top,textvariable=sv,width=8,justify="right");ent.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(3,0))
        controls[key]=(frame,scale,sv);scale.set(p[key]);scale.configure(command=lambda val:change(key,float(val),True))
        def confirm(e=None):
            low,high=lo,hi
            if key=="t":high=total_time()
            val=parse(sv.get(),low,high)
            if val is None:sv.set(fmt(p[key],digits));root.bell()
            else:change(key,val)
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,4))
    for label in (ROD,LOOP):ttk.Radiobutton(panel,text=label,value=label,variable=mode,command=lambda:mode_changed()).pack(anchor="w",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=8)
    common=ttk.Frame(panel);common.pack(fill="x")
    for args in PARAMS[:3]:add_control(common,*args)
    rodframe=ttk.Frame(panel)
    ttk.Label(rodframe,text="Abhängigkeitsdiagramm",font=("Arial",10,"bold")).pack(anchor="w",pady=(8,3))
    combo=ttk.Combobox(rodframe,textvariable=plot,values=PLOTS,state="readonly");combo.pack(fill="x")
    combo.bind("<<ComboboxSelected>>",lambda e:schedule())
    ttk.Separator(rodframe).pack(fill="x",pady=7)
    ttk.Label(rodframe,text="Bewegung des Leiterstabs",font=("Arial",10,"bold")).pack(anchor="w")
    add_control(rodframe,"x_rod","Position x / cm",0.,ROD_TRAVEL,.1,1)
    rod_buttons=ttk.Frame(rodframe);rod_buttons.pack(fill="x",pady=(6,4))
    rod_play=ttk.Button(rod_buttons,text="Start",command=lambda:toggle());rod_play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(rod_buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    ttk.Label(rodframe,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(rodframe,textvariable=speed,values=("0,25","0,5","1,0","2,0"),state="readonly",width=10).pack(anchor="w")
    loopframe=ttk.Frame(panel)
    for args in PARAMS[3:6]:add_control(loopframe,*args)
    ttk.Separator(loopframe).pack(fill="x",pady=6)
    ttk.Label(loopframe,text="Bewegungsart",font=("Arial",10,"bold")).pack(anchor="w")
    motion_combo=ttk.Combobox(loopframe,textvariable=motion,values=("Gleichförmig","Beschleunigt (a konstant)"),state="readonly")
    motion_combo.pack(fill="x",pady=(3,2));motion_combo.bind("<<ComboboxSelected>>",lambda e:motion_changed())
    accel_frame=ttk.Frame(loopframe)
    add_control(accel_frame,*PARAMS[6])
    timeframe=ttk.Frame(loopframe);timeframe.pack(fill="x")
    ttk.Separator(timeframe).pack(fill="x",pady=7)
    ttk.Label(timeframe,text="Zeit und Bewegung",font=("Arial",10,"bold")).pack(anchor="w")
    add_control(timeframe,"t","Zeit t / s",0.,total_time(),.01,3)
    buttons=ttk.Frame(timeframe);buttons.pack(fill="x",pady=(6,4))
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    ttk.Label(timeframe,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(timeframe,textvariable=speed,values=("0,25","0,5","1,0","2,0"),state="readonly",width=10).pack(anchor="w")
    foot=ttk.Frame(panel)
    ttk.Separator(foot).pack(fill="x",pady=8)
    ttk.Button(foot,text="Zurücksetzen",command=lambda:reset()).pack(fill="x")
    ttk.Label(foot,textvariable=status,wraplength=260,foreground="#647784").pack(anchor="w",pady=8)
    def stop():
        nonlocal playing,timer
        playing=False;play.configure(text="Start");rod_play.configure(text="Start")
        if timer is not None:root.after_cancel(timer);timer=None
    def rewind():
        stop()
        if mode.get()==ROD:
            set_rod_pos(ROD_TRAVEL if p["v"]<0 else 0.)
        else:set_time(0.)
    def tick():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();dt=(now-last)*float(speed.get().replace(",","."));last=now
        if mode.get()==ROD:
            vp=p["v"]
            if abs(vp)<1e-10:stop();return
            x=rod_position(p["x_rod"],p["v"],dt)
            set_rod_pos(x)
            if (vp>0 and x>=ROD_TRAVEL) or (vp<0 and x<=0.):stop()
            else:timer=root.after(50,tick)
            return
        t=p["t"]+dt
        T=total_time()
        set_time(t)
        if t>=T:stop()
        else:timer=root.after(50,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if mode.get()==ROD:
            vp=p["v"]
            if abs(vp)<1e-10:
                status.set("Keine Bewegung auf den Schienen: v = 0.");return
            if vp>0 and p["x_rod"]>=ROD_TRAVEL-1e-8:set_rod_pos(0.)
            elif vp<0 and p["x_rod"]<=1e-8:set_rod_pos(ROD_TRAVEL)
        elif p["t"]>=total_time()-1e-8:set_time(0.)
        playing=True;last=time.monotonic()
        (rod_play if mode.get()==ROD else play).configure(text="Pause");timer=root.after(50,tick)
    def update_motion_ui():
        accel_frame.pack_forget()
        if p.get("accelerated",False):accel_frame.pack(fill="x",before=timeframe)
        labels["v"].configure(text="Anfangsgeschw. v₀ / (cm/s)" if mode.get()==LOOP and p.get("accelerated",False) else PARAMS[2][1])
    def motion_changed():
        nonlocal updating
        stop();p["accelerated"]=motion.get()!="Gleichförmig";update_motion_ui()
        updating=True;controls["t"][1].configure(to=total_time());updating=False
        set_time(0.)
    def mode_changed():
        stop();rodframe.pack_forget();loopframe.pack_forget();foot.pack_forget()
        (rodframe if mode.get()==ROD else loopframe).pack(fill="x")
        foot.pack(fill="x");update_motion_ui();schedule()
    def reset():
        nonlocal updating
        stop();p.update(DEFAULTS);p["accelerated"]=False;motion.set("Gleichförmig");update_motion_ui();updating=True
        controls["t"][1].configure(to=total_time())
        for key,(frame,scale,sv) in controls.items():
            digits=3 if key=="t" else 1 if key=="x_rod" else next(x[-1] for x in PARAMS if x[0]==key)
            scale.set(p[key]);sv.set(fmt(p[key],digits))
        updating=False;plot.set(PLOTS[0]);speed.set("1,0");schedule()
    def press(e):
        nonlocal drag
        if mode.get()==LOOP and e.inaxes in axes and e.xdata is not None:
            stop();drag=True;set_time(e.xdata)
    def move(e):
        if drag and e.inaxes in axes and e.xdata is not None:set_time(e.xdata)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    mode_changed();refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_rod_value_and_units(self):
        r=rod(200,30,30)
        self.assertAlmostEqual(float(r["E"]),.06)
        self.assertAlmostEqual(float(r["U"]),18.)
    def test_rod_direction(self):
        for B,v in [(200,0),(0,30)]:
            self.assertAlmostEqual(float(rod(B,30,v)["U"]),0.)
        self.assertAlmostEqual(float(rod(-200,30,30)["U"]),-18.)
        self.assertAlmostEqual(float(rod(200,30,-30)["U"]),-18.)
        self.assertAlmostEqual(float(rod(200,30,15)["U"]),9.)
    def test_rod_motion(self):
        self.assertAlmostEqual(rod_position(0,30,1),30)
        self.assertAlmostEqual(rod_position(0,15,1),15)
        self.assertAlmostEqual(rod_position(30,-30,.5),15)
        self.assertAlmostEqual(rod_position(20,0,1),20)
        self.assertAlmostEqual(rod_position(55,30,1),60)
        self.assertAlmostEqual(rod_position(5,-30,1),0)
    def test_loop_phases(self):
        for v in (30.,-30.):
            r=loop(200,30,v,10,35,80,np.array([0.,1.,2.,3.5,5.]))
            np.testing.assert_allclose(r["U"],[0,180,0,-180,0])
            self.assertAlmostEqual(float(r["A"][2]),1050.)
        self.assertAlmostEqual(float(loop(-200,30,30,10,35,80,1.)["U"]),-180.)
    def test_wide_loop(self):
        r=loop(200,30,30,10,80,35,2.)
        self.assertAlmostEqual(float(r["A"]),1050.)
        self.assertAlmostEqual(float(r["U"]),0.)
    def test_stationary(self):
        r=loop(200,30,0,10,35,80,[0.,1.,2.])
        np.testing.assert_allclose(r["U"],0.)
        np.testing.assert_allclose(r["A"],525.)
    def test_flux_integral(self):
        for v in (-100.,-1.,1.,100.):
            for b,w in ((10.,20.),(80.,20.),(40.,40.)):
                t=np.array(event_times(v,b,w));m=(t[:-1]+t[1:])/2
                r=loop(450,17,v,34,b,w,m)
                flux=loop(450,17,v,34,b,w,t)["phi"]
                np.testing.assert_allclose(r["U"]*np.diff(t),34*np.diff(flux),atol=1e-9)
    def test_accelerated_loop(self):
        for a in (20.,-20.):
            r=loop(200,30,0,10,35,80,2.,a)
            self.assertAlmostEqual(float(r["v"]),2*a)
            self.assertAlmostEqual(float(r["A"]),840.)
            self.assertAlmostEqual(float(r["U"]),240.)
            T=duration(0,35,80,a)
            self.assertAlmostEqual(T,math.sqrt(2*(35+80+24)/abs(a)))
            self.assertAlmostEqual(float(loop(200,30,0,10,35,80,T,a)["A"]),0.)
        # Opposed acceleration: reversal and return through the field.
        r=loop(200,30,50,10,35,80,[1.,2.5,4.],-20.)
        self.assertAlmostEqual(float(r["A"][0]),float(r["A"][2]))
        self.assertAlmostEqual(float(r["U"][0]),-float(r["U"][2]))
        self.assertAlmostEqual(float(r["U"][1]),0.)
    def test_accelerated_integral(self):
        for v,a in [(0,20),(0,-20),(30,15),(-30,-15),(70,-10),(-70,10),(50,-20),(-50,20),(10,-50)]:
            for b,w in ((35.,80.),(80.,20.),(40.,40.)):
                t=np.array(event_times(v,b,w,a));m=(t[:-1]+t[1:])/2
                r=loop(450,17,v,34,b,w,m,a)
                flux=loop(450,17,v,34,b,w,t,a)["phi"]
                np.testing.assert_allclose(r["U"]*np.diff(t),34*np.diff(flux),atol=1e-8)
    def test_progressive_trace(self):
        for a in (0.,20.,-20.):
            for t in (0.,.75,2.,duration(30,35,80,a)):
                x,y,u=visible_trace(200,30,30,10,35,80,t,a)
                self.assertAlmostEqual(x[0],0.)
                self.assertAlmostEqual(x[-1],t)
                self.assertTrue(np.all(x<=t+1e-10))
                self.assertEqual(len(x),1 if t==0 else len(y))
                r=loop(200,30,30,10,35,80,t,a)
                self.assertAlmostEqual(y[-1],float(r["A"]))
                self.assertAlmostEqual(u[-1],float(r["U"]))
    def test_graphs(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7));c=FigureCanvasAgg(f)
        for mode in (ROD,LOOP):
            for p in (DEFAULTS.copy(),dict(DEFAULTS,B=0.,v=0.,d=5.),dict(DEFAULTS,B=-800.,v=-100.,b=80.,w=20.,d=60.,t=.5),dict(DEFAULTS,accelerated=True,v=0.,a=20.,t=2.)):
                for plot in (PLOTS if mode==ROD else (PLOTS[0],)):
                    draw(f,p,mode,plot);c.draw()

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

#!/usr/bin/env python3
"""Wirbelstrombremse / Waltenhofen'sches Pendel, Kursstufe 3.5.
Python 3, numpy, matplotlib, tkinter. --test: Modelltests.
Ersatzschleifenmodell für dünne Metallplatten im senkrechten, begrenzten Feld.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator
INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"
PENDULUM="Waltenhofen’sches Pendel"; LINEAR="Geradlinig bewegte Platte"
SOLID="Massive Platte"; SLOTTED="Geschlitzte Platte"
MATERIALS={"Aluminium":35e6,"Kupfer":58e6,"Nichtleiter":0.}
G=9.81
DEFAULTS=dict(B=250.,fw=10.,fringe=1.5,w=9.,h=8.,d=1.,mass=200.,L=40.,alpha0=25.,v=.45,slots=6.,T=8.,Tlin=2.,t=0.)
PARAMS=[
 ("B","B","mT",-800.,800.,10.,0),("fw","b","cm",4.,22.,.5,1),("fringe","a","cm",.5,4.,.1,1),
 ("w","w","cm",5.,15.,.5,1),("h","h","cm",4.,12.,.5,1),("d","d","mm",.5,3.,.1,1),("slots","N","",2.,12.,1.,0),
 ("mass","m","g",100.,500.,5.,0),("L","l","cm",25.,70.,1.,1),("alpha0","α₀","°",5.,45.,1.,1),
 ("v","v₀","m/s",.10,1.5,.05,2),("T","T","s",2.,15.,.5,1),("Tlin","T","s",.2,15.,.1,1)
]
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def adaptive(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=fmt(v,digits)
    return s.rstrip("0").rstrip(",") if digits else s
def field(p,x,enabled=True):
    """Signed B into page, tesla; smooth fringes, uniform in vertical direction."""
    x=np.asarray(x);a=p["fringe"]/100;b=p["fw"]/200
    return (p["B"]/1000 if enabled else 0)*.5*(np.tanh((x+b)/a)-np.tanh((x-b)/a))
def loop_geometry(p,plate,material):
    """Closed effective current paths, divided into independent fingers for slots."""
    N=1 if plate==SOLID else int(p["slots"])
    w=p["w"]/100/N;h=.78*p["h"]/100
    c=(np.arange(N)+.5-N/2)*w
    # In each cell, a current path with reduced width. Its conducting track
    # cross-section scales with cell width; this is a pedagogical approximation.
    path_w=.80*w;track=.20*w;sig=MATERIALS[material]
    R=2*(path_w+h)/(sig*p["d"]/1000*track) if sig>0 else math.inf
    return c,path_w,h,R
def coupling(p,x,plate,material,enabled=True):
    c,w,h,R=loop_geometry(p,plate,material)
    z=np.asarray(x,dtype=float)[...,None]+c
    # Positive field points into page; positive electric current CCW.
    K=h*(field(p,z+w/2,enabled)-field(p,z-w/2,enabled))
    k=np.sum(K*K/R,axis=-1) if math.isfinite(R) else np.zeros_like(np.asarray(x,dtype=float))
    return K,R,k
def currents(p,x,v,plate,material,enabled=True):
    K,R,k=coupling(p,x,plate,material,enabled)
    I=K*np.asarray(v)[...,None]/R if math.isfinite(R) else np.zeros_like(K)
    F=-k*np.asarray(v);P=k*np.asarray(v)**2
    return I,F,P,k
def span(p):return (p["fw"]+p["w"])/200+4*p["fringe"]/100
def duration(p,mode):return p["T"] if mode==PENDULUM else p["Tlin"]
def solve(p,mode,plate,material,enabled=True):
    """Return full trajectory with time, position, velocity, force and energy.
    Both modes: RK4 with step limited by maximum effective damping rate.
    """
    T=duration(p,mode);mass=p["mass"]/1000;ell=p["L"]/100
    if mode==LINEAR:
        # No external drive: m dv/dt = -k(x)v. Both plate types use the
        # same starting position, starting speed and observation time.
        x0=-span(p);v0=p["v"];end=max(span(p),x0+T*v0)
        gx=np.linspace(x0,end,max(3001,math.ceil((end-x0)/(p["fringe"]/100/30))+1))
        _,_,gk=coupling(p,gx,plate,material,enabled);kmax=float(np.max(gk))
        dt=min(.004,.15*mass/max(kmax,1e-12),p["fringe"]/100/(10*v0))
        N=max(2,math.ceil(T/dt)+1);t=np.linspace(0,T,N);dt=t[1]-t[0]
        x=np.empty(N);v=np.empty(N);Q=np.empty(N);x[0]=x0;v[0]=v0;Q[0]=0.
        def rhs(a,b):
            k=float(np.interp(a,gx,gk))
            return b,-k*b/mass,k*b*b
        for i in range(N-1):
            a,b=x[i],v[i];u=rhs(a,b);v1=rhs(a+dt*u[0]/2,b+dt*u[1]/2);w1=rhs(a+dt*v1[0]/2,b+dt*v1[1]/2);z1=rhs(a+dt*w1[0],b+dt*w1[1])
            x[i+1]=a+dt*(u[0]+2*v1[0]+2*w1[0]+z1[0])/6
            v[i+1]=max(0.,b+dt*(u[1]+2*v1[1]+2*w1[1]+z1[1])/6)
            Q[i+1]=Q[i]+dt*(u[2]+2*v1[2]+2*w1[2]+z1[2])/6
        theta=np.zeros_like(t);I,F,P,k=currents(p,x,v,plate,material,enabled)
        Ek=.5*mass*v*v;Ep=np.zeros_like(t)
    else:
        # A dense interpolation table makes the numerical time integration cheap.
        gx=np.linspace(-ell,ell,3001);_,_,gk=coupling(p,gx,plate,material,enabled);kmax=float(np.max(gk))
        dt=min(.004,.15*mass/max(kmax,1e-12));N=max(2,math.ceil(T/dt)+1);t=np.linspace(0,T,N);dt=t[1]-t[0]
        theta=np.empty(N);omega=np.empty(N);Q=np.empty(N)
        theta[0]=-math.radians(p["alpha0"]);omega[0]=0.;Q[0]=0.
        def rhs(a,b):
            c=math.cos(a);k=float(np.interp(ell*math.sin(a),gx,gk));vx=ell*c*b
            return b,-G/ell*math.sin(a)-k*c*c*b/mass,k*vx*vx
        for i in range(N-1):
            a,b=theta[i],omega[i];u=rhs(a,b);v1=rhs(a+dt*u[0]/2,b+dt*u[1]/2);w1=rhs(a+dt*v1[0]/2,b+dt*v1[1]/2);z1=rhs(a+dt*w1[0],b+dt*w1[1])
            theta[i+1]=a+dt*(u[0]+2*v1[0]+2*w1[0]+z1[0])/6;omega[i+1]=b+dt*(u[1]+2*v1[1]+2*w1[1]+z1[1])/6
            Q[i+1]=Q[i]+dt*(u[2]+2*v1[2]+2*w1[2]+z1[2])/6
        x=ell*np.sin(theta);v=ell*np.cos(theta)*omega;I,F,P,k=currents(p,x,v,plate,material,enabled)
        Ek=.5*mass*(ell*omega)**2;Ep=mass*G*ell*(1-np.cos(theta))
    return dict(t=t,x=x,v=v,theta=theta,I=I,F=F,P=P,k=k,Ek=Ek,Ep=Ep,Q=Q,E=Ek+Ep)
def at(p,data,t,plate,material,enabled=True):
    ts=data["t"];t=max(0.,min(float(ts[-1]),t));r={k:float(np.interp(t,ts,data[k])) for k in ("x","v","theta","Ek","Ep","Q","E")}
    I,F,P,k=currents(p,r["x"],r["v"],plate,material,enabled);r.update(I=I,F=float(F),P=float(P),k=float(k));return r
def visible(data,t,key):
    ts=data["t"];i=np.searchsorted(ts,t,side="right");xs=ts[:i];ys=data[key][:i]
    if i==0 or abs(xs[-1]-t)>1e-12:xs=np.r_[xs,t];ys=np.r_[ys,np.interp(t,ts,data[key])]
    # Limit plotted points, but retain current endpoint.
    stride=max(1,len(xs)//1200);idx=np.unique(np.r_[np.arange(0,len(xs),stride),len(xs)-1])
    return xs[idx],ys[idx]
def arrow(ax,a,b,c=GREEN,lw=2,scale=12):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=c,zorder=8))
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=8)
def schematic(ax,p,mode,plate,material,enabled,r,show_currents=True):
    ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off");title(ax,"Pendel im Magnetfeld" if mode==PENDULUM else "Platte im begrenzten Magnetfeld")
    ell=p["L"]/100;w=p["w"]/100;h=p["h"]/100;fw=p["fw"]/100;fr=p["fringe"]/100
    reach=max(ell*math.sin(math.radians(p["alpha0"])) if mode==PENDULUM else max(span(p),abs(r["x"])),fw/2+3*fr)+w/2
    scale=5.1/max(reach,.12);scale=min(scale,32.)
    cx=6;cy=2.3 if mode==PENDULUM else 4.3
    x=cx+scale*r["x"]
    if mode==PENDULUM:
        # Vertical position follows pendulum; plate orientation kept upright in model.
        vertical_scale=min(scale,4.35/ell);py=cy+vertical_scale*ell
        y=cy+vertical_scale*ell*(1-math.cos(r["theta"]))
        ax.plot([cx,x],[py,y+h*scale/2],color=INK,lw=2,zorder=4)
        ax.plot([cx,cx],[py,cy],color="#a4b4bc",lw=.8,ls="--");ax.plot([cx-.65,cx+.65],[py+.10,py+.10],color=INK,lw=2)
        ax.plot(cx,py,"o",color=INK,ms=5,zorder=6)
    else:y=cy
    # Field is static, vertically uniform. Fading stripes show fringe region.
    fy0=max(.75,cy-h*scale/2-.23);fy1=min(6.6,cy+h*scale/2+(1.40 if mode==PENDULUM else .23))
    if enabled and abs(p["B"])>1e-9:
        edge=fw/2+3*fr
        for z in np.linspace(-edge,edge,45):
            frac=abs(float(field(p,z,enabled)))/(abs(p["B"])/1000)
            ax.add_patch(Rectangle((cx+z*scale-edge*scale/44,fy0),2*edge*scale/44,fy1-fy0,fc=BLUE,alpha=.27*frac,ec="none",zorder=0))
        for z in np.linspace(-edge,edge,13):
            frac=abs(float(field(p,z,enabled)))/(abs(p["B"])/1000)
            if frac>.08:
                for yy in np.linspace(fy0+.23,fy1-.23,5):ax.text(cx+z*scale,yy,"×" if p["B"]>0 else "·",ha="center",va="center",color=BLUE,alpha=min(.9,.22+.65*frac),fontsize=12,zorder=1)
        ax.text(11.45,7.88,r"$\vec B$ "+("(in die Ebene)" if p["B"]>0 else "(aus der Ebene)"),ha="right",color=BLUE,fontsize=9)
    else:ax.text(11.45,7.88,r"$B=0$",ha="right",color=BLUE,fontsize=10)
    pw=w*scale;ph=h*scale
    # Transparent conductive sheet, cuts from lower edge, solid header.
    color="#b4c6cf" if MATERIALS[material]>0 else "#e2d8be"
    ax.add_patch(Rectangle((x-pw/2,y-ph/2),pw,ph,fc=color,alpha=.65,ec=INK,lw=1.5,zorder=3))
    if plate==SLOTTED:
        for i in range(1,int(p["slots"])):
            sx=x-pw/2+i*pw/int(p["slots"]);ax.plot([sx,sx],[y-ph/2,y+ph*.39],color="white",lw=2.2,zorder=5);ax.plot([sx,sx],[y-ph/2,y+ph*.39],color=INK,lw=.5,zorder=6)
    if show_currents and MATERIALS[material]>0:
        cs,lw,lh,R=loop_geometry(p,plate,material);imax=max(abs(r["I"])) if len(r["I"]) else 0.
        for off,I in zip(cs,r["I"]):
            if abs(I)<1e-5 or abs(I)<imax*.035:continue
            u=x+off*scale;hw=lw*scale/2;hh=lh*scale/2;sg=np.sign(I);alpha=.45+.5*abs(I)/max(imax,1e-12)
            ax.add_patch(Rectangle((u-hw,y-hh),2*hw,2*hh,fc="none",ec=ORANGE,lw=1.35,alpha=alpha,zorder=7))
            arrow(ax,(u+sg*hw*.70,y+hh),(u-sg*hw*.70,y+hh),ORANGE,1.4,8)
            arrow(ax,(u-sg*hw*.70,y-hh),(u+sg*hw*.70,y-hh),ORANGE,1.4,8)
    if abs(r["v"])>1e-7:
        sg=np.sign(r["v"]);yy=y+ph/2+.24
        arrow(ax,(x,yy),(x+sg*.85,yy),GREEN);ax.text(x+sg*.42,yy+.19,r"$\vec v_x$",color=GREEN,fontsize=10,ha="center")
    if abs(r["F"])>1e-7:
        sg=np.sign(r["F"]);yy=max(.50,y-ph/2-.32);arrow(ax,(x,yy),(x+sg*.90,yy),RED,2.4)
        ax.text(x+sg*1.04,yy,r"$\vec F_{\mathrm{mag}}$",color=RED,fontsize=9,ha="right" if sg<0 else "left",va="center")
    ax.text(.45,7.86,plate+" · "+material,color=INK,fontsize=10,ha="left")
    ax.text(.45,.14,"Wirbelstromrichtungen schematisch (Ersatzschleifenmodell).",color="#647784",fontsize=8,ha="left")
def draw(fig,p,mode,plate,material,enabled,data,reference=None,show_currents=True,show_energy=False):
    fig.clear();fig.set_facecolor("white");t=p["t"];T=duration(p,mode);r=at(p,data,t,plate,material,enabled)
    gs=fig.add_gridspec(1,2,left=.034,right=.98,bottom=.07,top=.93,width_ratios=[1,1.18],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.28,1],hspace=.20)
    schematic(fig.add_subplot(lg[0]),p,mode,plate,material,enabled,r,show_currents)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Momentanwerte und Energiebilanz")
    rows=[(r"$x$",adaptive(r["x"]*100)+" cm",INK),(r"$v_x$",adaptive(r["v"])+" m/s",GREEN),(r"$F_{\mathrm{mag}}$",adaptive(r["F"]*1000)+" mN",RED),(r"$P_R$",adaptive(r["P"]*1000)+" mW",ORANGE)]
    if mode==PENDULUM:rows.insert(0,(r"$\alpha$",adaptive(math.degrees(r["theta"]))+"°",INK));rows.extend([(r"$E_{\mathrm{kin}}$",adaptive(r["Ek"]*1000)+" mJ",GREEN),(r"$E_{\mathrm{pot}}$",adaptive(r["Ep"]*1000)+" mJ",BLUE)])
    rows.append((r"$Q$ (Joule-Wärme)",adaptive(r["Q"]*1000)+" mJ",ORANGE))
    if mode==LINEAR:
        rows.insert(2,(r"$a_x$",adaptive(r["F"]/(p["mass"]/1000))+" m/s²",RED))
        rows.insert(-1,(r"$E_{\mathrm{kin}}$",adaptive(r["Ek"]*1000)+" mJ",GREEN))
    for i,(label,val,c) in enumerate(rows):
        yy=.94-i*.085;info.text(.02,yy,label,va="center",fontsize=9.5,color=c);info.text(.98,yy,val,va="center",ha="right",fontsize=9.5,color=c);info.axhline(yy-.041,xmin=.02,xmax=.98,color="#e1e7eb",lw=.75)
    info.text(.02,.17,r"$F_{\mathrm{mag}}=-k(x)\,v_x,\quad P_R=k(x)\,v_x^2$",fontsize=12,color=INK)
    info.text(.02,.066,r"$E_{\mathrm{kin}}+E_{\mathrm{pot}}+Q\approx E_0$" if mode==PENDULUM else r"$E_{\mathrm{kin}}+Q\approx E_{\mathrm{kin},0}$",fontsize=11,color=INK)
    rg=gs[1].subgridspec(3,1,hspace=.66);axes=[]
    def chart(ax,key,label,heading,c,factor=1):
        title(ax,heading);xs,ys=visible(data,t,key);ax.plot(xs,ys*factor,color=c,lw=2)
        maxval=max(.01,float(np.max(np.abs(data[key])))*factor)
        if reference is not None:
            ds,lab=reference;xx,yy=visible(ds,t,key);ax.plot(xx,yy*factor,color="#7d8992",ls="--",lw=1.5,label=lab);maxval=max(maxval,float(np.max(np.abs(ds[key])))*factor);ax.legend(loc="upper right",fontsize=7.5)
        ax.set_ylim((-1.15*maxval,1.15*maxval) if key not in ("Q","E") and not (key=="v" and mode==LINEAR) else (0,1.15*maxval))
        ax.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=label);ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8)
        ax.spines[["top","right"]].set_visible(False);ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(4))
        f=FuncFormatter(lambda v,pos:adaptive(v));ax.xaxis.set_major_formatter(f);ax.yaxis.set_major_formatter(f);ax.tick_params(labelsize=8);ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
        ax.axvline(t,color=PURPLE,ls=":",lw=1.1);ax.plot(t,float(np.interp(t,data["t"],data[key]))*factor,"o",color=PURPLE,ms=5,zorder=5,clip_on=False);axes.append(ax)
    chart(fig.add_subplot(rg[0]),"theta" if mode==PENDULUM else "x",r"$\alpha$ / °" if mode==PENDULUM else r"$x$ / cm","Auslenkung" if mode==PENDULUM else "Position",BLUE,180/math.pi if mode==PENDULUM else 100)
    chart(fig.add_subplot(rg[1]),"v",r"$v_x$ / (m/s)","Geschwindigkeit",GREEN)
    chart(fig.add_subplot(rg[2]),"Q" if show_energy else "F",r"$Q$ / mJ" if show_energy else r"$F_{\mathrm{mag}}$ / mN","Joule-Wärme" if show_energy else "Magnetische Bremskraft",ORANGE if show_energy else RED,1000)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Wirbelstrombremse und Waltenhofen’sches Pendel");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Wirbelstrombremse und Waltenhofen’sches Pendel",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Wirbelströme, magnetische Bremskraft und Dämpfung").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();mode=tk.StringVar(value=PENDULUM);plate=tk.StringVar(value=SOLID);material=tk.StringVar(value="Aluminium");enabled=tk.BooleanVar(value=True);comparison=tk.BooleanVar(value=True);show_currents=tk.BooleanVar(value=True);show_energy=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None;data=None;reference=None;dirty=True
    def total():return duration(p,mode.get())
    def refresh():
        nonlocal pending,axes,data,reference,dirty
        pending=None
        if dirty:
            data=solve(p,mode.get(),plate.get(),material.get(),enabled.get());reference=None
            if comparison.get():
                other=SLOTTED if plate.get()==SOLID else SOLID
                reference=(solve(p,mode.get(),other,material.get(),enabled.get()),"Vergleich: "+other)
            dirty=False
        axes=draw(fig,p,mode.get(),plate.get(),material.get(),enabled.get(),data,reference,show_currents.get(),show_energy.get());canvas.draw_idle()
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
        nonlocal dirty
        if updating:return
        stop()
        if key=="t":set_time(value);return
        a=next(x for x in PARAMS if x[0]==key);lo,hi,step=a[3:6]
        if from_scale:value=round(value/step)*step
        if key=="slots":value=round(value)
        value=max(lo,min(hi,value))
        if p[key]!=value:p[key]=value;p["t"]=0.;dirty=True
        sync((key,"t"));schedule()
    def add_control(parent,key,label,unit=""):
        lo,hi=limits(key);frame=ttk.Frame(parent);frame.pack(fill="x",pady=(2,2))
        top=ttk.Frame(frame);top.pack(fill="x");ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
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
        ttk.Label(parent,text=desc).pack(anchor="w",pady=(2,0));a=next(x for x in PARAMS if x[0]==key);add_control(parent,key,a[1],a[2])
    def select(parent,var,values):
        box=ttk.Combobox(parent,textvariable=var,values=values,state="readonly");box.pack(fill="x",pady=2);box.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Label(panel,text="Versuchsanordnung",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,3))
    select(panel,mode,(PENDULUM,LINEAR));select(panel,plate,(SOLID,SLOTTED));select(panel,material,tuple(MATERIALS))
    ttk.Checkbutton(panel,text="Magnetfeld eingeschaltet",variable=enabled,command=lambda:changed()).pack(anchor="w",pady=3)
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Messung und Wiedergabe",font=("Arial",11,"bold")).pack(anchor="w")
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=(4,4));play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    add_control(panel,"t","t","s");ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w");ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    ttk.Checkbutton(panel,text="Vergleich massive/geschlitzte Platte",variable=comparison,command=lambda:compare_change()).pack(anchor="w",pady=3)
    ttk.Checkbutton(panel,text="Wirbelstromrichtungen anzeigen",variable=show_currents,command=schedule).pack(anchor="w",pady=2)
    ttk.Checkbutton(panel,text="Joule-Wärme statt Kraftdiagramm",variable=show_energy,command=schedule).pack(anchor="w",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Magnetfeld",font=("Arial",11,"bold")).pack(anchor="w")
    for k,d in (("B","Flussdichte (positiv: in die Ebene)"),("fw","Feldbreite"),("fringe","Breite des Randübergangs")):add_param(panel,k,d)
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Platte",font=("Arial",11,"bold")).pack(anchor="w")
    for k,d in (("w","Breite"),("h","Höhe"),("d","Dicke"),("slots","Anzahl Teilstreifen"),("mass","Bewegte Gesamtmasse")):add_param(panel,k,d)
    settings=ttk.Frame(panel);settings.pack(fill="x");pend_frame=ttk.Frame(settings)
    ttk.Separator(pend_frame).pack(fill="x",pady=6);ttk.Label(pend_frame,text="Pendel",font=("Arial",11,"bold")).pack(anchor="w")
    for k,d in (("L","Pendellänge"),("alpha0","Anfangsauslenkung"),("T","Versuchsdauer")):add_param(pend_frame,k,d)
    lin_frame=ttk.Frame(settings);ttk.Separator(lin_frame).pack(fill="x",pady=6);ttk.Label(lin_frame,text="Geradlinige Bewegung",font=("Arial",11,"bold")).pack(anchor="w");add_param(lin_frame,"v","Anfangsgeschwindigkeit");add_param(lin_frame,"Tlin","Versuchsdauer")
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Die gestrichelte Vergleichskurve verwendet dieselbe Masse und dieselben übrigen Parameter. Zeitmarke anklicken oder ziehen.",wraplength=275,foreground="#647784").pack(anchor="w",pady=4)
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
        pend_frame.pack_forget();lin_frame.pack_forget();(pend_frame if mode.get()==PENDULUM else lin_frame).pack(fill="x")
        _,s,_,e=controls["B"];state="normal" if enabled.get() else "disabled";s.configure(state=state);e.configure(state=state)
    def changed():
        nonlocal dirty
        stop();dirty=True;wave_ui();set_time(0.)
    def compare_change():
        nonlocal dirty
        dirty=True;schedule()
    def reset():
        nonlocal dirty
        stop();p.update(DEFAULTS);mode.set(PENDULUM);plate.set(SOLID);material.set("Aluminium");enabled.set(True);comparison.set(True);show_currents.set(True);show_energy.set(False);speed.set("1,0");dirty=True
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
    def test_field(self):
        p=DEFAULTS.copy();self.assertAlmostEqual(float(field(p,0)),p["B"]/1000,delta=.001)
        np.testing.assert_array_equal(field(p,np.linspace(-.2,.2,9),False),0.)
    def test_no_current(self):
        p=DEFAULTS.copy()
        for mat,on in (("Nichtleiter",True),("Aluminium",False)):
            I,F,P,k=currents(p,np.linspace(-.2,.2,11),.5,SOLID,mat,on);np.testing.assert_array_equal(I,0.);np.testing.assert_array_equal(F,0.);np.testing.assert_array_equal(P,0.)
    def test_lenz(self):
        p=DEFAULTS.copy();x=np.linspace(-.2,.2,101)
        for plate in (SOLID,SLOTTED):
            I,F,P,k=currents(p,x,.5,plate,"Aluminium");J,Gg,Q,kk=currents(dict(p,B=-p["B"]),x,.5,plate,"Aluminium")
            np.testing.assert_allclose(I,-J);np.testing.assert_allclose(F,Gg);np.testing.assert_allclose(-F*.5,P);self.assertTrue(np.all(F<=0))
            j,f,q,k=currents(p,x,-.5,plate,"Aluminium");np.testing.assert_allclose(j,-I);np.testing.assert_allclose(f,-F)
    def test_slots(self):
        p=DEFAULTS.copy();x=np.linspace(-.20,.20,2001);_,_,a=coupling(p,x,SOLID,"Aluminium");_,_,b=coupling(p,x,SLOTTED,"Aluminium")
        self.assertLess(float(np.max(b)),.35*float(np.max(a)))
        integ=np.trapezoid if hasattr(np,"trapezoid") else np.trapz;self.assertLess(integ(b,x),.3*integ(a,x))
    def test_pendulum_energy(self):
        p=DEFAULTS.copy()
        for plate in (SOLID,SLOTTED):
            z=solve(p,PENDULUM,plate,"Aluminium");self.assertTrue(np.all(np.diff(z["Q"])>=-1e-10));np.testing.assert_allclose(z["E"]+z["Q"],z["E"][0],atol=2e-6)
        a=solve(p,PENDULUM,SOLID,"Aluminium",False);np.testing.assert_allclose(a["E"],a["E"][0],atol=1e-7)
    def test_comparison(self):
        p=DEFAULTS.copy();a=solve(p,PENDULUM,SOLID,"Aluminium");b=solve(p,PENDULUM,SLOTTED,"Aluminium");self.assertLess(a["E"][-1],b["E"][-1])
    def test_linear(self):
        p=DEFAULTS.copy();z=solve(p,LINEAR,SOLID,"Aluminium");self.assertAlmostEqual(z["x"][0],-span(p));self.assertGreater(z["Q"][-1],0);self.assertTrue(np.all(z["F"]<=0));self.assertTrue(np.all(np.diff(z["v"])<=1e-12));self.assertTrue(np.all(z["v"]>=0))
        b=solve(p,LINEAR,SLOTTED,"Aluminium");self.assertLess(z["v"][-1],b["v"][-1]);self.assertLess(z["x"][-1],b["x"][-1])
        np.testing.assert_allclose(z["Ek"]+z["Q"],z["Ek"][0],atol=2e-6)
        np.testing.assert_allclose(b["Ek"]+b["Q"],b["Ek"][0],atol=2e-6)
        ts,y=visible(z,.1,"F");self.assertTrue(np.all(ts<=.1+1e-12));self.assertAlmostEqual(ts[-1],.1)
    def test_linear_no_field(self):
        p=DEFAULTS.copy()
        for mat,on in (("Nichtleiter",True),("Aluminium",False)):
            z=solve(p,LINEAR,SOLID,mat,on)
            np.testing.assert_allclose(z["v"],p["v"]);np.testing.assert_allclose(z["x"],-span(p)+p["v"]*z["t"],atol=1e-10)
            np.testing.assert_array_equal(z["Q"],0.)
    def test_linear_strong_braking(self):
        p=dict(DEFAULTS,B=800.,mass=100.,d=3.,v=.1)
        z=solve(p,LINEAR,SOLID,"Kupfer")
        self.assertTrue(np.all(np.diff(z["v"])<=1e-12));self.assertTrue(np.all(z["v"]>=0))
        self.assertLess(z["v"][-1],.001);np.testing.assert_allclose(z["Ek"]+z["Q"],z["Ek"][0],atol=2e-6)
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7.5));c=FigureCanvasAgg(f);p=DEFAULTS.copy()
        for mode in (PENDULUM,LINEAR):
            for plate in (SOLID,SLOTTED):
                a=solve(p,mode,plate,"Aluminium");p["t"]=duration(p,mode)*.45;draw(f,p,mode,plate,"Aluminium",True,a);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

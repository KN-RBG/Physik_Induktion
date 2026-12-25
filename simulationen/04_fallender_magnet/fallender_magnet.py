#!/usr/bin/env python3
"""Fallender Magnet durch eine Spule – Kursstufe JG1/JG2, Abschnitt 3.3.
Python 3, numpy, matplotlib, tkinter. --test startet die Modelltests.
Koaxialer schlanker Stabmagnet, axial verteilte Dipole; Spule mit gleichmäßig
verteilten Windungen. Messkonvention U = n dPhi/dt vor Lenz.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Arc, Circle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"
MU0=4*math.pi*1e-7; G=9.81
SINGLE="Einzelspule"; OPPOSITE="Doppelspule – gegensinnig"; SAME="Doppelspule – gleichsinnig"
FREE="Freier Fall"; UNIFORM="Konstante Geschwindigkeit"
NODES,WEIGHTS=np.polynomial.legendre.leggauss(24)
DEFAULTS=dict(h=15.,v0=0.,v=2.,lm=5.,moment=.8,R=3.,lc=3.,n1=300.,n2=300.,gap=5.,pol=1,t=0.)
PARAMS=[
 ("h","h","cm",2.,50.,.5,1),("v0","v₀","m/s",0.,5.,.1,2),("v","v","m/s",.1,5.,.1,2),
 ("lm","lₘ","cm",1.,12.,.5,1),("moment","m","A·m²",.1,3.,.05,2),
 ("R","R","cm",1.5,8.,.1,1),("lc","l","cm",.5,10.,.5,1),
 ("n1","n₁","",20.,1000.,10.,0),("n2","n₂","",20.,1000.,10.,0),("gap","d","cm",.5,30.,.5,1)
]
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def adaptive(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=fmt(v,digits)
    return s.rstrip("0").rstrip(",") if digits else s
def centers(p,mode):
    return [0.] if mode==SINGLE else [0.,(p["lc"]+p["gap"])/100]
def bounds(p,mode):
    clearance=(p["h"]+.5*(p["lm"]+p["lc"]))/100
    return -clearance,centers(p,mode)[-1]+clearance
def duration(p,mode,motion):
    a,b=bounds(p,mode);dist=b-a
    if motion==UNIFORM:return dist/p["v"]
    return 2*dist/(p["v0"]+math.sqrt(p["v0"]**2+2*G*dist))
def trajectory(p,mode,motion,t):
    t=np.asarray(t,dtype=float);start,_=bounds(p,mode)
    if motion==UNIFORM:return start+p["v"]*t,np.full_like(t,p["v"])
    return start+p["v0"]*t+.5*G*t*t,p["v0"]+G*t
def turn_flux(x,R,lm,m):
    """Signed flux per loop (Wb) and spatial derivative (Wb/m).
    x = magnet centre minus turn position. Uniform distribution of axial dipoles.
    """
    xp=x+lm/2;xm=x-lm/2
    fac=MU0*m/(2*lm)
    F=lambda q:q/np.sqrt(R*R+q*q)
    dF=lambda q:R*R/(R*R+q*q)**1.5
    return fac*(F(xp)-F(xm)),fac*(dF(xp)-dF(xm))
def coil_flux(p,z,c):
    """Average flux per winding and derivative of a finite-length coil."""
    x=np.asarray(z,dtype=float)[...,None]-c-NODES*p["lc"]/200
    phi,der=turn_flux(x,p["R"]/100,p["lm"]/100,p["moment"]*p["pol"])
    return .5*np.sum(phi*WEIGHTS,axis=-1),.5*np.sum(der*WEIGHTS,axis=-1)
def model(p,mode,motion,t):
    z,v=trajectory(p,mode,motion,t)
    phi1,d1=coil_flux(p,z,0.);U1=p["n1"]*d1*v*1000
    phi2=np.zeros_like(z);U2=np.zeros_like(z)
    if mode!=SINGLE:
        phi2,d2=coil_flux(p,z,centers(p,mode)[1]);sign=-1 if mode==OPPOSITE else 1
        U2=sign*p["n2"]*d2*v*1000
    return dict(z=z,v=v,phi1=phi1*1000,phi2=phi2*1000,U1=U1,U2=U2,U=U1+U2)
def trace(p,mode,motion,end):
    T=duration(p,mode,motion);end=max(0.,min(T,end))
    # Extra points for narrow coils and high velocity, to preserve pulse peaks.
    n=max(2,math.ceil(1000*end/T)+1) if end>0 else 1
    t=np.linspace(0,end,n);return t,model(p,mode,motion,t)
def arrow(ax,p,q,color=GREEN,lw=2,scale=12):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=color,zorder=6))
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=8)
def schematic(ax,p,mode,r):
    ax.set(xlim=(-4.4,6.1),ylim=(-.24,10.15),aspect="equal");ax.axis("off");title(ax,"Magnet und Induktionsspule" if mode==SINGLE else "Doppelspule – gegensinnig" if mode==OPPOSITE else "Doppelspule – gleichsinnig")
    start,end=bounds(p,mode)
    top=start-p["lm"]/200;bot=end+p["lm"]/200
    Y=lambda z:9.55-(z-top)*8.75/(bot-top)
    cy=[Y(c) for c in centers(p,mode)]
    radius=1.48+.85*(p["R"]-1.5)/6.5;coil_h=abs(Y(p["lc"]/200)-Y(-p["lc"]/200))
    ax.plot([0,0],[.5,9.8],color="#a4b4bc",lw=.8,ls="--",zorder=0)
    # Back halves of windings; front halves over the magnet show the coil aperture.
    for y in cy:
        ax.add_patch(Rectangle((-radius,y-coil_h/2),2*radius,coil_h,facecolor="#fbf4e8",edgecolor="none",alpha=.6,zorder=0))
        nturn=max(4,min(9,round(p["lc"]/.6)))
        for yy in np.linspace(y+coil_h/2,y-coil_h/2,nturn):
            ax.add_patch(Arc((0,yy),2*radius,.34,theta1=0,theta2=180,color=ORANGE,lw=1.2,alpha=.72,zorder=1))
    # Magnet (N side red, S side green), physical axial length; width schematic.
    zm=float(r["z"]);ym=Y(zm);hm=abs(Y(zm-p["lm"]/200)-Y(zm+p["lm"]/200));w=.78
    colors=(RED,GREEN) if p["pol"]==1 else (GREEN,RED);letters=("N","S") if p["pol"]==1 else ("S","N")
    for j in (0,1):
        y=ym+(1-j)*hm/2
        ax.add_patch(Rectangle((-w/2,y-hm/2),w,hm/2,fc=colors[j],ec=INK,lw=.8,zorder=3))
        if hm>.6:ax.text(0,y-hm/4,letters[j],ha="center",va="center",color="white",fontweight="bold",fontsize=9,zorder=7)
        else:ax.text(-w/2-.16,y-hm/4,letters[j],ha="right",va="center",color=colors[j],fontweight="bold",fontsize=8,zorder=7)
    label_y=list(cy)
    if len(cy)==2 and cy[0]-cy[1]<.85:
        mid=(cy[0]+cy[1])/2;label_y=[mid+.425,mid-.425]
    for i,y in enumerate(cy):
        for yy in np.linspace(y+coil_h/2,y-coil_h/2,max(4,min(9,round(p["lc"]/.6)))):
            ax.add_patch(Arc((0,yy),2*radius,.34,theta1=180,theta2=360,color=ORANGE,lw=1.65,zorder=5))
        label=r"Spule $1$" if i==0 else r"Spule $2$"
        if mode==SINGLE:label="Spule"
        ly=label_y[i]
        if abs(ly-y)>.01:ax.plot([-radius,-radius-.12,-radius-.22],[y,y,ly],color=ORANGE,lw=.8)
        ax.text(-radius-.26,ly+.09,label,ha="right",va="center",color=ORANGE,fontsize=9)
        ax.text(-radius-.26,ly-.18,rf"$n_{i+1}={int(p['n1' if i==0 else 'n2'])}$",ha="right",va="top",color=ORANGE,fontsize=8)
    # Continuous non-crossing series circuit to voltmeter.
    ytop=cy[0]+coil_h/2;ybot=cy[-1]-coil_h/2;my=(ytop+ybot)/2;mx=4.55;mr=.32
    wire=dict(color=ORANGE,lw=1.65,zorder=5)
    upper=max(ytop,my+.57);lower=min(ybot,my-.57)
    ax.plot([radius,radius+.35,radius+.35,mx,mx],[ytop,ytop,upper,upper,my+mr],**wire)
    ax.plot([radius,radius+.35,radius+.35,mx,mx],[ybot,ybot,lower,lower,my-mr],**wire)
    if mode!=SINGLE:
        a=cy[0]-coil_h/2;b=cy[1]+coil_h/2;k=radius+.68
        ax.plot([radius,k,k,radius],[a,a,b,b],**wire)
    ax.add_patch(Circle((mx,my),mr,fc="white",ec=INK,lw=1.6,zorder=6));ax.text(mx,my,"V",ha="center",va="center",color=INK,fontsize=10,zorder=7)
    ax.text(mx+.5,my,r"$U_{\mathrm{ind}}$",ha="left",va="center",color=INK,fontsize=10)
    if abs(float(r["U"]))>1e-9:
        ax.text(mx+.25,my+.44,"+" if r["U"]>0 else "−",color=RED if r["U"]>0 else BLUE,fontsize=11)
        ax.text(mx+.25,my-.58,"−" if r["U"]>0 else "+",color=BLUE if r["U"]>0 else RED,fontsize=11)
    if r["v"]>1e-10:
        vx=-3.65;vy=max(1.05,min(9.,ym));arrow(ax,(vx,vy+.35),(vx,vy-.45),GREEN,1.8);ax.text(vx-.15,vy,r"$v$",ha="right",va="center",fontsize=11,color=GREEN)
    ax.text(-4.12,-.12,"Abmessungen quer zur Fallrichtung schematisch",fontsize=8,color="#647784",ha="left")
def draw(fig,p,mode,motion,show_parts=True):
    fig.clear();fig.set_facecolor("white");t=p["t"];T=duration(p,mode,motion);r=model(p,mode,motion,t)
    gs=fig.add_gridspec(1,2,left=.034,right=.98,bottom=.07,top=.93,width_ratios=[1,1.28],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.78,1.0],hspace=.20)
    ax=fig.add_subplot(lg[0]);schematic(ax,p,mode,r)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Momentanwerte")
    tt,z=trace(p,mode,motion,t);_,full=trace(p,mode,motion,T)
    rows=[(r"$t$",adaptive(t,3)+" s",INK),(r"$z$ (ab Spulenmitte 1, nach unten)",adaptive(float(r["z"])*100)+" cm",INK),(r"$v$",adaptive(float(r["v"]))+" m/s",GREEN)]
    if show_parts and mode!=SINGLE:rows.extend([(r"$U_1$",adaptive(float(r["U1"]))+" mV",BLUE),(r"$U_2$",adaptive(float(r["U2"]))+" mV",ORANGE)])
    rows += [(r"$U_{\mathrm{ind}}$",adaptive(float(r["U"]))+" mV",PURPLE),(r"$U_{\max}$ (bisher)",adaptive(float(np.max(z["U"])))+" mV",RED),(r"$U_{\min}$ (bisher)",adaptive(float(np.min(z["U"])))+" mV",BLUE)]
    for i,(label,val,c) in enumerate(rows):
        yy=.94-i*.09;info.text(.02,yy,label,va="center",fontsize=9.5,color=c);info.text(.98,yy,val,va="center",ha="right",fontsize=9.5,color=c);info.axhline(yy-.044,xmin=.02,xmax=.98,color="#e1e7eb",lw=.75)
    info.text(.02,.13,r"$U_{\mathrm{ind}}=n\,\frac{\mathrm{d}\Phi}{\mathrm{d}t}$" if mode==SINGLE else r"$U_{\mathrm{ind}}=U_1+U_2$",color=INK,fontsize=12)
    info.text(.02,.015,"Messpolung vor Lenz; Spule ideal unbelastet.",color="#647784",fontsize=8.5)
    rg=gs[1].subgridspec(2,1,height_ratios=[1,1.8],hspace=.40);axes=[]
    def chart(ax,key,label,heading,c):
        title(ax,heading);ax.plot(tt,z[key],color=c,lw=2,zorder=4,label=r"$U_{\mathrm{ind}}$" if key=="U" else None)
        if key=="U" and show_parts and mode!=SINGLE:
            ax.plot(tt,z["U1"],color=BLUE,ls="--",lw=1.3,label=r"$U_1$")
            ax.plot(tt,z["U2"],color=ORANGE,ls="--",lw=1.3,label=r"$U_2$")
            ax.legend(loc="upper right",fontsize=8,ncol=3,framealpha=.85)
        if key=="U":
            keys=("U","U1","U2") if show_parts and mode!=SINGLE else ("U",)
            hi=max(.1,*(float(np.max(np.abs(full[k]))) for k in keys));ax.set_ylim(-1.16*hi,1.16*hi)
            ax.fill_between(tt,0,z[key],where=z[key]>=0,color=PURPLE,alpha=.10,interpolate=True)
            ax.fill_between(tt,0,z[key],where=z[key]<=0,color=ORANGE,alpha=.10,interpolate=True)
        else:ax.set_ylim(0,1.15*max(.1,float(np.max(full[key]))))
        ax.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=label);ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8)
        ax.spines[["top","right"]].set_visible(False);ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(5))
        f=FuncFormatter(lambda v,pos:adaptive(v));ax.xaxis.set_major_formatter(f);ax.yaxis.set_major_formatter(f);ax.tick_params(labelsize=8);ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
        ax.axvline(t,color=PURPLE,ls=":",lw=1.1);ax.plot(t,float(r[key]),"o",color=PURPLE,ms=5,zorder=6,clip_on=False);axes.append(ax)
    chart(fig.add_subplot(rg[0]),"v",r"$v$ / (m/s)","Fallgeschwindigkeit",GREEN)
    chart(fig.add_subplot(rg[1]),"U",r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung",PURPLE)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Fallender Magnet durch eine Spule");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Fallender Magnet durch eine Spule",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Bewegung des Magneten, Induktionsspannung und gegensinnig gewickelte Doppelspule").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();mode=tk.StringVar(value=SINGLE);motion=tk.StringVar(value=FREE);pol=tk.StringVar(value="Nordpol oben");show_parts=tk.BooleanVar(value=True);speed=tk.StringVar(value="0,25")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None
    def total():return duration(p,mode.get(),motion.get())
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get(),motion.get(),show_parts.get());canvas.draw_idle()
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
        if key in ("n1","n2"):value=round(value)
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
    def add_group(parent,keys):
        for key in keys:
            a=next(x for x in PARAMS if x[0]==key);add_control(parent,key,a[1],a[2])
    ttk.Label(panel,text="Versuchsanordnung",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,3))
    combo=ttk.Combobox(panel,textvariable=mode,values=(SINGLE,OPPOSITE,SAME),state="readonly");combo.pack(fill="x");combo.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Messung und Wiedergabe",font=("Arial",11,"bold")).pack(anchor="w")
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=(4,4))
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    add_control(panel,"t","t","s")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    parts=ttk.Checkbutton(panel,text="Einzelspannungen anzeigen",variable=show_parts,command=schedule);parts.pack(anchor="w",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Bewegung",font=("Arial",11,"bold")).pack(anchor="w")
    box=ttk.Combobox(panel,textvariable=motion,values=(FREE,UNIFORM),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Label(panel,text="Freier Abstand zu Spule 1 am Start").pack(anchor="w",pady=(3,0));add_group(panel,("h",))
    add_group(panel,("v0","v"))
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Stabmagnet",font=("Arial",11,"bold")).pack(anchor="w")
    box=ttk.Combobox(panel,textvariable=pol,values=("Nordpol oben","Südpol oben"),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Label(panel,text="Magnetlänge, magnetisches Dipolmoment").pack(anchor="w",pady=(3,0));add_group(panel,("lm","moment"))
    ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text="Spule(n)",font=("Arial",11,"bold")).pack(anchor="w")
    ttk.Label(panel,text="Radius, Länge, Windungszahl").pack(anchor="w");add_group(panel,("R","lc","n1","n2"))
    ttk.Label(panel,text="Freier Abstand zwischen den Spulen").pack(anchor="w");add_group(panel,("gap",))
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Zeitmarke im Diagramm anklicken oder ziehen. Wiedergabe in Zeitlupe empfohlen.",wraplength=275,foreground="#647784").pack(anchor="w",pady=4)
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
        for key,active in (("v0",motion.get()==FREE),("v",motion.get()==UNIFORM),("n2",mode.get()!=SINGLE),("gap",mode.get()!=SINGLE)):
            _,scale,_,ent=controls[key];state="normal" if active else "disabled";scale.configure(state=state);ent.configure(state=state)
        parts.configure(state="normal" if mode.get()!=SINGLE else "disabled")
    def changed():
        stop();p["pol"]=1 if pol.get()=="Nordpol oben" else -1;wave_ui();set_time(0.)
    def reset():
        stop();p.update(DEFAULTS);mode.set(SINGLE);motion.set(FREE);pol.set("Nordpol oben");show_parts.set(True);speed.set("0,25")
        sync(controls);wave_ui();schedule()
    def press(e):
        nonlocal drag
        if e.inaxes in axes and e.xdata is not None:
            stop();drag=True;set_time(e.xdata)
    def move(e):
        if drag and e.inaxes in axes and e.xdata is not None:set_time(e.xdata)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    wave_ui();sync(controls);refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_motion(self):
        for mode in (SINGLE,OPPOSITE,SAME):
            for motion in (FREE,UNIFORM):
                p=DEFAULTS.copy();T=duration(p,mode,motion);start,end=bounds(p,mode);z,v=trajectory(p,mode,motion,[0.,T]);self.assertAlmostEqual(z[0],start);self.assertAlmostEqual(z[1],end)
                self.assertAlmostEqual(v[1],p["v"] if motion==UNIFORM else math.sqrt(p["v0"]**2+2*G*(end-start)))
    def test_symmetry(self):
        p=DEFAULTS.copy();x=np.linspace(-.2,.2,101);phi,d=coil_flux(p,x,0.)
        np.testing.assert_allclose(phi,phi[::-1],atol=1e-15);np.testing.assert_allclose(d,-d[::-1],atol=1e-15)
        self.assertAlmostEqual(float(d[50]),0.,places=13)
    def test_derivative(self):
        p=DEFAULTS.copy()
        for x in (-.08,-.03,.0,.04,.1):
            phi,d=coil_flux(p,x,0.);estimate=(coil_flux(p,x+1e-6,0.)[0]-coil_flux(p,x-1e-6,0.)[0])/2e-6
            self.assertAlmostEqual(d,estimate,places=9)
    def test_polarity_and_turns(self):
        p=DEFAULTS.copy();t=.16;r=model(p,SINGLE,FREE,t)
        self.assertAlmostEqual(model(dict(p,pol=-1),SINGLE,FREE,t)["U"],-r["U"])
        self.assertAlmostEqual(model(dict(p,n1=p["n1"]*2),SINGLE,FREE,t)["U"],2*r["U"])
    def test_double(self):
        p=DEFAULTS.copy();t=np.linspace(0,duration(p,OPPOSITE,FREE),200)
        a=model(p,OPPOSITE,FREE,t);b=model(p,SAME,FREE,t)
        np.testing.assert_allclose(a["U1"],b["U1"]);np.testing.assert_allclose(a["U2"],-b["U2"]);np.testing.assert_allclose(a["U"],a["U1"]+a["U2"])
    def test_peak_asymmetry(self):
        p=DEFAULTS.copy();_,a=trace(p,SINGLE,FREE,duration(p,SINGLE,FREE));_,b=trace(p,SINGLE,UNIFORM,duration(p,SINGLE,UNIFORM))
        self.assertGreater(abs(np.min(a["U"])),np.max(a["U"]))
        self.assertAlmostEqual(np.max(b["U"]),-np.min(b["U"]),places=7)
    def test_integral(self):
        for mode in (SINGLE,OPPOSITE,SAME):
            p=DEFAULTS.copy();t,z=trace(p,mode,FREE,duration(p,mode,FREE));a=model(p,mode,FREE,0.);b=model(p,mode,FREE,t[-1]);sign=-1 if mode==OPPOSITE else 1
            expected=p["n1"]*(b["phi1"]-a["phi1"])+sign*p["n2"]*(b["phi2"]-a["phi2"])
            integral=np.trapezoid(z["U"],t) if hasattr(np,"trapezoid") else np.trapz(z["U"],t)
            self.assertAlmostEqual(integral,expected,places=5)
    def test_progressive_and_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7.5));c=FigureCanvasAgg(f)
        for mode in (SINGLE,OPPOSITE,SAME):
            for motion in (FREE,UNIFORM):
                p=DEFAULTS.copy();T=duration(p,mode,motion)
                for t in (0.,T*.6,T):
                    ts,z=trace(p,mode,motion,t);self.assertTrue(np.all(ts<=t));self.assertAlmostEqual(ts[-1],t);self.assertAlmostEqual(float(z["U"][-1]),float(model(p,mode,motion,t)["U"]))
                    p["t"]=t;draw(f,p,mode,motion);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

#!/usr/bin/env python3
"""Kursstufe – Induktion durch Flussdichteänderung (Kapitel 3.2).
Python 3, tkinter, numpy, matplotlib. Start: python induktion_flussdichteaenderung.py
Selbsttest: --test. SI-Umrechnung: l in cm, A in cm², B in mT, U in mV.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse, Circle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator

INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"
MU0=4*math.pi*1e-7
RAMP="Lineare Stromrampe"; CONSTANT="Konstanter Strom"; SINE="Sinus"; TRIANGLE="Dreieck"; FREE="Freier Verlauf"
MODES=(RAMP,CONSTANT,SINE,TRIANGLE,FREE)
DEFAULTS=dict(nerr=500.,l=40.,mur=1.,nind=200.,A=20.,I0=0.,I1=3.,amp=2.,I2=1.,I3=-2.,I4=0.,T=3.,t=0.,t1=0.)
PARAMS=[
 ("nerr","Windungszahl Erregerspule",100.,1500.,10.,0),
 ("l","Länge der Erregerspule / cm",20.,100.,1.,1),
 ("mur","Relative Permeabilität",1.,100.,1.,1),
 ("nind","Windungszahl Induktionsspule",10.,500.,10.,0),
 ("A","Spulenfläche A / cm²",5.,80.,1.,1),
 ("I0","Anfangsstrom / A",-5.,5.,.1,2),
 ("I1","Endstrom / A",-5.,5.,.1,2),
 ("amp","Stromamplitude / A",0.,5.,.1,2),
 ("I2","Strom I₂ / A",-5.,5.,.1,2),
 ("I3","Strom I₃ / A",-5.,5.,.1,2),
 ("I4","Strom I₄ / A",-5.,5.,.1,2),
 ("T","Rampendauer / s",.2,10.,.1,2),
]
def fmt(x,n=2):
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def adaptive(x,n=2):
    if x==0:return "0"
    d=max(n,min(9,2-int(math.floor(math.log10(abs(x))))))
    s=fmt(x,d)
    return s.rstrip("0").rstrip(",") if d else s
def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def duration(p,mode):return p["T"]*1.4 if mode==RAMP else p["T"]
def knots(p,mode):
    T=p["T"]
    if mode==RAMP:return np.array([0.,.2*T,1.2*T,1.4*T])
    if mode==TRIANGLE:return np.array([0.,.5*T,T])
    if mode==FREE:return np.linspace(0,T,5)
    return np.array([0.,T])
def current(p,mode,t):
    t=np.asarray(t,dtype=float);T=p["T"]
    if mode==SINE:
        omega=2*math.pi/T
        return p["I0"]+p["amp"]*np.sin(omega*t),p["amp"]*omega*np.cos(omega*t)
    if mode==CONSTANT:return np.full_like(t,p["I0"]),np.zeros_like(t)
    ks=knots(p,mode)
    values=np.array([p["I0"],p["I0"],p["I1"],p["I1"]] if mode==RAMP else [p["I0"],p["I1"],p["I0"]] if mode==TRIANGLE else [p[f"I{i}"] for i in range(5)])
    slopes=np.diff(values)/np.diff(ks)
    # Right-hand derivative at inner vertices. At the final time use left limit.
    seg=np.clip(np.searchsorted(ks,t,side="right")-1,0,len(slopes)-1)
    return np.interp(t,ks,values),slopes[seg]
def model(p,mode,t):
    i,di=current(p,mode,t)
    k=MU0*p["mur"]*p["nerr"]/(p["l"]/100.)*1000. # mT/A
    B=k*i;dB=k*di
    U=p["nind"]*p["A"]*1e-4*dB # n * cm² * mT/s -> mV
    return dict(I=i,dI=di,B=B,dB=dB,U=U,k=k)
def measurement_bounds(p,mode,t1,t2):
    # During a linear ramp use only the changing interval (not the holds).
    if mode==RAMP:
        lo=.2*p["T"];hi=1.2*p["T"]
        t1=max(lo,min(hi,t1));t2=max(lo,min(hi,t2))
    return t1,t2
def secant(p,mode,t1,t2):
    t1,t2=measurement_bounds(p,mode,t1,t2)
    dt=t2-t1
    if dt<=1e-12:return None
    a=model(p,mode,t1);b=model(p,mode,t2)
    dI=float(b["I"]-a["I"]);dB=float(b["B"]-a["B"])
    return dict(t1=t1,t2=t2,dt=dt,dI=dI,dB=dB,slope=dI/dt,mean=p["nind"]*p["A"]*1e-4*dB/dt)
def trace(p,mode,end):
    T=duration(p,mode);end=min(T,max(0.,float(end)))
    if end==0:
        now=model(p,mode,0.)
        return np.array([0.]),{k:np.array([float(now[k])]) for k in ("I","B","U")}
    bounds=sorted(set([float(x) for x in knots(p,mode) if x<end]+[end]))
    times=[];result={k:[] for k in ("I","B","U")}
    for a,b in zip(bounds[:-1],bounds[1:]):
        if b<=a:continue
        samples=np.linspace(a,b,max(2,math.ceil(240*(b-a)/T)+1))
        z=model(p,mode,samples)
        if mode!=SINE:z["U"]=np.full_like(samples,float(model(p,mode,(a+b)/2)["U"]))
        times.extend(samples)
        for k in result:result[k].extend(z[k])
    z=model(p,mode,end);times.append(end)
    for k in result:result[k].append(float(z[k]))
    return np.asarray(times),{k:np.asarray(v) for k,v in result.items()}
def arrow(ax,p,q,color=GREEN,lw=2,scale=12):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=color,zorder=6))
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=7)
def schematic(ax,p,r):
    ax.set(xlim=(0,12),ylim=(0,8),aspect="equal");ax.axis("off");title(ax,"Erregerspule und Induktionsspule")
    l,xr,y=1.3,10.7,4.35;h=2.2
    ax.fill_between([l,xr],[y-h,y-h],[y+h,y+h],color="#e9f2f7",alpha=.7,zorder=0)
    # Large solenoid, turns schematically compressed. Inner pickup coil has smaller cross-section.
    for x in np.linspace(l,xr,15):
        ax.add_patch(Ellipse((x,y),.70,2*h,fill=False,edgecolor="#708d9f",lw=1.3,zorder=1))
    ax.text(2.85,7.35,r"Erregerspule ($n_{\mathrm{err}}$)",color=INK,ha="center",fontsize=10)
    r_pick=.65+.65*math.sqrt(p["A"]/80.)
    xl,xh=4.2,7.8
    for x in np.linspace(xl,xh,7):
        ax.add_patch(Ellipse((x,y),.60,2*r_pick,fill=False,edgecolor=ORANGE,lw=2.0,zorder=4))
    # Pickup leads and voltmeter above the solenoid; terminals are fixed.
    mx=6.0;my=6.9
    ax.plot([xl,xl,mx-.35],[y+r_pick,my,my],color=ORANGE,lw=1.8,zorder=4)
    ax.plot([xh,xh,mx+.35],[y+r_pick,my,my],color=ORANGE,lw=1.8,zorder=4)
    ax.add_patch(Circle((mx,my),.35,fc="white",ec=INK,lw=1.5,zorder=5));ax.text(mx,my,"V",ha="center",va="center",color=INK,zorder=6)
    ax.text(mx,my+.68,r"$U_{\mathrm{ind}}$",ha="center",va="center",fontsize=10,color=INK)
    u=float(r["U"])
    if abs(u)>1e-12:
        ax.text(mx-.55,my+.32,"+" if u>0 else "−",color=RED if u>0 else BLUE,ha="center",fontsize=12)
        ax.text(mx+.55,my+.32,"−" if u>0 else "+",color=BLUE if u>0 else RED,ha="center",fontsize=12)
    ax.text(6.0,1.82,r"Induktionsspule ($n_{\mathrm{ind}}, A$)",ha="center",va="top",color=ORANGE,fontsize=9.5)
    # Ideal programmable current source: symbol and leads.
    yb=.85;mid=6.
    ax.plot([l,l,mid-.38],[y-h,yb,yb],color=INK,lw=1.7)
    ax.plot([xr,xr,mid+.38],[y-h,yb,yb],color=INK,lw=1.7)
    ax.add_patch(Circle((mid,yb),.38,fc="white",ec=INK,lw=1.5))
    arrow(ax,(mid-.23,yb),(mid+.23,yb),INK,lw=1.2,scale=9)
    ax.text(mid,yb-.60,"Gesteuerte Stromquelle",ha="center",fontsize=9,color=INK)
    I=float(r["I"]);B=float(r["B"])
    if abs(I)>1e-12:
        sg=np.sign(I);arrow(ax,(2.3-.62*sg,yb),(2.3+.62*sg,yb),GREEN);ax.text(2.3,yb+.28,r"$I_{\mathrm{err}}$",ha="center",color=GREEN,fontsize=10)
    else:ax.text(2.3,yb+.28,r"$I_{\mathrm{err}}=0$",ha="center",color=GREEN,fontsize=10)
    if abs(B)>1e-12:
        sg=np.sign(B)
        for xc in (2.7,6.,9.2):arrow(ax,(xc-.72*sg,y),(xc+.72*sg,y),BLUE,lw=1.8)
        ax.text(2.7,y+.25,r"$\vec B$",ha="center",color=BLUE,fontsize=10)
    else:ax.text(2.7,y,r"$B=0$",ha="center",color=BLUE,fontsize=10)

def draw(fig,p,mode,show_secant=True,show_tangent=False):
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(1,2,left=.035,right=.975,bottom=.085,top=.93,width_ratios=[1,1.12],wspace=.25)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.32,1.15],hspace=.17)
    ax=fig.add_subplot(lg[0]);info=fig.add_subplot(lg[1]);info.axis("off")
    t=p["t"];t1=min(p["t1"],t);T=duration(p,mode);r=model(p,mode,t);m=secant(p,mode,t1,t)
    schematic(ax,p,r)
    title(info,"Momentanwerte und Messintervall")
    rows=[(r"$I_{\mathrm{err}}$",adaptive(float(r["I"]))+" A"),(r"$\mathrm{d}I_{\mathrm{err}}/\mathrm{d}t$",adaptive(float(r["dI"]))+" A/s"),(r"$B$",adaptive(float(r["B"]))+" mT"),(r"$\mathrm{d}B/\mathrm{d}t$",adaptive(float(r["dB"]))+" mT/s"),(r"$U_{\mathrm{ind}}$",adaptive(float(r["U"]))+" mV")]
    if show_secant:
        rows.extend([(r"$\Delta t$",adaptive(m["dt"])+" s" if m else "—"),(r"$\Delta I_{\mathrm{err}}/\Delta t$",adaptive(m["slope"])+" A/s" if m else "—"),(r"$\overline{U}_{\mathrm{ind}}$",adaptive(m["mean"])+" mV" if m else "—")])
    for i,(label,val) in enumerate(rows):
        yy=.94-i*.092
        info.text(.04,yy,label,va="center",fontsize=9.5,color=INK);info.text(.96,yy,val,va="center",ha="right",fontsize=9.5,color=INK)
        info.axhline(yy-.044,xmin=.03,xmax=.97,color="#e1e7eb",lw=.8)
    info.text(.04,.13,r"$B=\mu_0\mu_r\,\frac{n_{\mathrm{err}}}{l_{\mathrm{err}}} I_{\mathrm{err}}$",fontsize=12,color=INK)
    info.text(.04,.015,r"$U_{\mathrm{ind}}=n_{\mathrm{ind}} A\,\frac{\mathrm{d}B}{\mathrm{d}t}$",fontsize=12,color=INK)
    tt,z=trace(p,mode,t);_,full=trace(p,mode,T)
    rg=gs[1].subgridspec(3,1,hspace=.74);axes=[]
    for i,(key,unit,heading,c) in enumerate([("I",r"$I_{\mathrm{err}}$ / A","Erregerstrom",ORANGE),("B",r"$B$ / mT","Magnetische Flussdichte",GREEN),("U",r"$U_{\mathrm{ind}}$ / mV","Induktionsspannung",BLUE)]):
        a=fig.add_subplot(rg[i]);title(a,heading);a.plot(tt,z[key],color=c,lw=2);a.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=unit)
        maxval=max(abs(float(np.min(full[key]))),abs(float(np.max(full[key]))),.05)
        # Fixed axes throughout a run, without showing future curve.
        a.set_ylim(-1.16*maxval,1.16*maxval);a.grid(color="#dce3e8",lw=.7);a.axhline(0,color="#adbcc5",lw=.8)
        a.spines[["top","right"]].set_visible(False);a.xaxis.set_major_locator(MaxNLocator(6));a.yaxis.set_major_locator(MaxNLocator(4))
        f=FuncFormatter(lambda x,pos:adaptive(x));a.xaxis.set_major_formatter(f);a.yaxis.set_major_formatter(f);a.tick_params(labelsize=8);a.xaxis.label.set_size(10);a.yaxis.label.set_size(10)
        a.axvline(t,color=PURPLE,ls="--",lw=1.1);a.plot(t,float(r[key]),"o",color=PURPLE,ms=5,zorder=5,clip_on=False)
        if show_secant and m:
            start,end=m["t1"],m["t2"]
            a.axvline(start,color=RED,ls=":",lw=1.);a.plot(start,float(model(p,mode,start)[key]),"o",color=RED,ms=4,zorder=5)
            if abs(end-t)>1e-10:
                a.axvline(end,color=RED,ls=":",lw=1.)
                if key!="U":a.plot(end,float(model(p,mode,end)[key]),"o",color=RED,ms=4,zorder=5)
        if key=="I":
            if show_secant and m:
                start,end=m["t1"],m["t2"]
                y1=float(model(p,mode,start)["I"]);y2=float(model(p,mode,end)["I"])
                a.plot([start,end],[y1,y2],color=RED,ls="--",lw=1.2)
                a.plot([start,end,end],[y1,y1,y2],color=RED,ls=":",lw=1.2)
                if abs(end-start)>.08*T:a.text((end+start)/2,y1-.075*maxval,r"$\Delta t$",ha="center",va="top",color=RED,fontsize=8)
                if abs(y2-y1)>.1*maxval:a.text(end-.025*T,(y1+y2)/2,r"$\Delta I$",ha="right",color=RED,fontsize=8)
            if show_tangent and t>0:
                x0=max(0,t-.16*T);x=np.array([x0,t]);y=float(r["I"])+float(r["dI"])*(x-t)
                a.plot(x,y,color=PURPLE,ls="-.",lw=1.4)
        if key=="U":a.fill_between(tt,0,z[key],where=z[key]>=0,color=BLUE,alpha=.12,interpolate=True);a.fill_between(tt,0,z[key],where=z[key]<=0,color=ORANGE,alpha=.12,interpolate=True)
        axes.append(a)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Induktion durch Flussdichteänderung");root.geometry("1370x880");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Induktion durch Flussdichteänderung",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Erregerspule und Induktionsspule · Untersuchung der zeitlichen Änderung des Magnetfeldes").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    sc.grid(row=0,column=0,sticky="nsew");sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(10.7,7),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULTS.copy();mode=tk.StringVar(value=RAMP);show_secant=tk.BooleanVar(value=True);show_tangent=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=None;playing=False;last=0.;updating=False;timer=None
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get(),show_secant.get(),show_tangent.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def interval_limits():
        if mode.get()==RAMP:
            lo=.2*p["T"];return lo,max(lo,min(p["t"],1.2*p["T"]))
        return 0.,p["t"]
    def sync_times():
        nonlocal updating
        updating=True
        lo,hi=interval_limits();p["t1"]=max(lo,min(hi,p["t1"]))
        for key in ("t","t1"):
            fr,scale,sv,label=controls[key]
            if key=="t":scale.configure(from_=0.,to=duration(p,mode.get()))
            else:scale.configure(from_=lo,to=max(lo+1e-12,hi))
            scale.set(p[key]);sv.set(fmt(p[key],3))
        updating=False
    def set_time(t,t1=False):
        if t1:
            lo,hi=interval_limits();p["t1"]=max(lo,min(hi,float(t)))
        else:
            p["t"]=max(0.,min(duration(p,mode.get()),float(t)));p["t1"]=min(p["t"],p["t1"])
        sync_times();schedule()
    def change(key,value,from_scale=False):
        nonlocal updating
        if updating:return
        if key in ("t","t1"):
            stop();set_time(value,key=="t1");return
        lo,hi,step,digits=next(x[2:] for x in PARAMS if x[0]==key)
        if from_scale:value=round(value/step)*step
        if key in ("nerr","nind"):value=round(value)
        old=p[key];p[key]=min(hi,max(lo,value))
        updating=True;controls[key][1].set(p[key]);controls[key][2].set(fmt(p[key],digits));updating=False
        if p[key]!=old:
            stop();p["t"]=p["t1"]=0.;sync_times()
        schedule()
    def add_control(parent,key,label,lo,hi,step,digits):
        frame=ttk.Frame(parent);frame.pack(fill="x",pady=(3,3))
        top=ttk.Frame(frame);top.pack(fill="x")
        lab=ttk.Label(top,text=label,font=("Arial",10,"italic"));lab.pack(side="left")
        sv=tk.StringVar(value=fmt(p[key],digits));ent=ttk.Entry(top,textvariable=sv,width=8,justify="right");ent.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(3,0))
        controls[key]=(frame,scale,sv,lab);scale.set(p[key]);scale.configure(command=lambda val:change(key,float(val),True))
        def confirm(e=None):
            low,high=interval_limits() if key=="t1" else (lo,duration(p,mode.get()) if key=="t" else hi)
            val=parse(sv.get(),low,high)
            if val is None:sv.set(fmt(p[key],digits));root.bell()
            elif key not in ("t","t1") or abs(val-p[key])>.0005:change(key,val)
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    ttk.Label(panel,text="Stromverlauf",font=("Arial",11,"bold")).pack(anchor="w",pady=(4,3))
    combo=ttk.Combobox(panel,textvariable=mode,values=MODES,state="readonly");combo.pack(fill="x",pady=(0,4))
    combo.bind("<<ComboboxSelected>>",lambda e:mode_changed())
    wave=ttk.Frame(panel);wave.pack(fill="x")
    for args in PARAMS[5:]:add_control(wave,*args)
    ttk.Separator(panel).pack(fill="x",pady=6)
    ttk.Label(panel,text="Induktionsspule",font=("Arial",11,"bold")).pack(anchor="w")
    for args in PARAMS[3:5]:add_control(panel,*args)
    ttk.Separator(panel).pack(fill="x",pady=6)
    ttk.Label(panel,text="Erregerspule",font=("Arial",11,"bold")).pack(anchor="w")
    for args in PARAMS[:3]:add_control(panel,*args)
    ttk.Separator(panel).pack(fill="x",pady=6)
    ttk.Label(panel,text="Messung und Wiedergabe",font=("Arial",11,"bold")).pack(anchor="w")
    add_control(panel,"t","Messzeitpunkt t / s",0.,duration(p,mode.get()),.01,3)
    add_control(panel,"t1","Intervallbeginn t₁ / s",0.,1.,.01,3)
    ttk.Checkbutton(panel,text="Sekante / Steigungsdreieck",variable=show_secant,command=lambda:schedule()).pack(anchor="w",pady=2)
    ttk.Checkbutton(panel,text="Tangente",variable=show_tangent,command=lambda:schedule()).pack(anchor="w",pady=2)
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=(6,4))
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3))
    ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,25","0,5","1,0","2,0"),state="readonly",width=10).pack(anchor="w")
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Klick: Messzeitpunkt. Umschalt-Klick: Intervallbeginn. Bei der Stromrampe nur im Änderungsabschnitt.",wraplength=275,foreground="#647784").pack(anchor="w",pady=4)
    def stop():
        nonlocal playing,timer
        playing=False;play.configure(text="Start")
        if timer is not None:root.after_cancel(timer);timer=None
    def rewind():stop();p["t1"]=0.;set_time(0.)
    def tick():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();t=p["t"]+(now-last)*float(speed.get().replace(",","."));last=now
        set_time(t)
        if t>=duration(p,mode.get()):stop()
        else:timer=root.after(50,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if p["t"]>=duration(p,mode.get())-1e-8:p["t1"]=0.;set_time(0.)
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(50,tick)
    def wave_ui():
        active={RAMP:("I0","I1","T"),CONSTANT:("I0","T"),SINE:("I0","amp","T"),TRIANGLE:("I0","I1","T"),FREE:("I0","I1","I2","I3","I4","T")}[mode.get()]
        for key in ("I0","I1","amp","I2","I3","I4","T"):controls[key][0].pack_forget()
        for key in active:controls[key][0].pack(fill="x",pady=(3,3))
        controls["I0"][3].configure(text={CONSTANT:"Erregerstrom / A",SINE:"Gleichanteil / A",FREE:"Strom I₀ / A"}.get(mode.get(),"Anfangsstrom / A"))
        controls["I1"][3].configure(text={TRIANGLE:"Spitzenstrom / A",FREE:"Strom I₁ / A"}.get(mode.get(),"Endstrom / A"))
        controls["T"][3].configure(text={RAMP:"Rampendauer / s",SINE:"Periodendauer / s",TRIANGLE:"Periodendauer / s"}.get(mode.get(),"Versuchsdauer / s"))
    def mode_changed():
        stop();p["t"]=p["t1"]=0.;wave_ui();sync_times();schedule()
    def reset():
        nonlocal updating
        stop();p.update(DEFAULTS);mode.set(RAMP);show_secant.set(True);show_tangent.set(False);speed.set("1,0");updating=True
        for key,(_,scale,sv,_) in controls.items():
            digits=3 if key in ("t","t1") else next(x[-1] for x in PARAMS if x[0]==key)
            scale.set(p[key]);sv.set(fmt(p[key],digits))
        updating=False;wave_ui();sync_times();schedule()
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
    def test_ramp_and_units(self):
        p=DEFAULTS.copy();r=model(p,RAMP,2.)
        self.assertAlmostEqual(r["k"],math.pi/2)
        self.assertAlmostEqual(float(r["dI"]),1.)
        self.assertAlmostEqual(float(r["U"]),.4*math.pi/2)
        np.testing.assert_allclose(model(p,RAMP,[0.,.3,1.,3.7,4.2])["U"],[0,0,.2*math.pi,0,0])
    def test_reverse_and_constant(self):
        p=dict(DEFAULTS,I0=3.,I1=0.)
        self.assertLess(float(model(p,RAMP,1.)["U"]),0.)
        np.testing.assert_allclose(model(p,CONSTANT,[0.,1.,2.,3.])["U"],0.)
        p["I1"]=3.;np.testing.assert_allclose(model(p,RAMP,np.linspace(0,4.2,21))["U"],0.)
    def test_scaling(self):
        p=DEFAULTS.copy();u=float(model(p,RAMP,1.)["U"])
        for key in ("nerr","mur","nind","A"):
            d=dict(p,**{key:2*p[key]});self.assertAlmostEqual(float(model(d,RAMP,1.)["U"]),2*u)
        for key in ("l","T"):
            d=dict(p,**{key:2*p[key]});t=2. if key=="T" else 1.;self.assertAlmostEqual(float(model(d,RAMP,t)["U"]),u/2)
    def test_waveforms(self):
        p=dict(DEFAULTS,I0=1.,I1=3.,amp=2.,T=4.)
        i,di=current(p,SINE,[0.,1.,2.,3.,4.]);np.testing.assert_allclose(i,[1,3,1,-1,1],atol=1e-12);np.testing.assert_allclose(di,[math.pi,0,-math.pi,0,math.pi],atol=1e-12)
        i,di=current(p,TRIANGLE,[0.,1.,2.,3.,4.]);np.testing.assert_allclose(i,[1,2,3,2,1]);np.testing.assert_allclose(di,[1,1,-1,-1,-1])
        i,_=current(p,FREE,[0.,1.,2.,3.,4.]);np.testing.assert_allclose(i,[1,3,1,-2,0])
    def test_secant(self):
        p=DEFAULTS.copy();r=secant(p,RAMP,.6,3.6)
        self.assertAlmostEqual(r["slope"],1.);self.assertAlmostEqual(r["mean"],float(model(p,RAMP,2.)["U"]))
        self.assertIsNone(secant(p,RAMP,1.,1.))
        # Neither the leading nor the trailing constant-current hold changes the measured ramp slope.
        self.assertIsNone(secant(p,RAMP,0.,.3))
        q=secant(p,RAMP,0.,2.);self.assertAlmostEqual(q["t1"],.6);self.assertAlmostEqual(q["slope"],1.)
        q=secant(p,RAMP,0.,4.2);self.assertAlmostEqual(q["t1"],.6);self.assertAlmostEqual(q["t2"],3.6);self.assertAlmostEqual(q["dt"],3.);self.assertAlmostEqual(q["slope"],1.)
        p=dict(DEFAULTS,I0=3.,I1=0.);q=secant(p,RAMP,0.,4.2);self.assertAlmostEqual(q["slope"],-1.)
    def test_integral(self):
        for mode in MODES:
            p=dict(DEFAULTS,I0=-2.,I1=4.,amp=3.)
            t,z=trace(p,mode,duration(p,mode))
            integral=np.trapezoid(z["U"],t) if hasattr(np,"trapezoid") else np.trapz(z["U"],t)
            a=model(p,mode,0.);b=model(p,mode,duration(p,mode))
            self.assertAlmostEqual(integral,p["nind"]*p["A"]*1e-4*(b["B"]-a["B"]),places=7)
    def test_progressive_trace(self):
        p=DEFAULTS.copy()
        for mode in MODES:
            for t in (0.,.32,duration(p,mode)):
                x,z=trace(p,mode,t);self.assertAlmostEqual(float(x[-1]),t);self.assertTrue(np.all(x<=t+1e-12))
                if t==0:self.assertEqual(len(x),1)
                r=model(p,mode,t)
                for k in ("I","B","U"):self.assertAlmostEqual(float(z[k][-1]),float(r[k]))
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,7));c=FigureCanvasAgg(f)
        for mode in MODES:
            for p in (DEFAULTS.copy(),dict(DEFAULTS,t=2.,t1=.8),dict(DEFAULTS,I0=-5.,I1=-5.,amp=0.,nind=500.,mur=100.,T=.2,t=.1)):
                draw(f,p,mode,True,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

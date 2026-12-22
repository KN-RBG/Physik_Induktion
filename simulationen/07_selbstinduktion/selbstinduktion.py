#!/usr/bin/env python3
"""Selbstinduktion beim Ein- und Ausschalten – Physik Kursstufe, Kap. 3.6.
Python 3, numpy, matplotlib, tkinter. --test: automatische Tests.
Reale Spule (L, R_Sp) parallel zu R_2; idealer Umschaltvorgang mit Entladepfad.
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
ON="Einschalten"; OFF="Ausschalten"; BOTH="Ein- und Ausschalten"
DEFAULT=dict(U=6.,L=20.,Rs=10.,R2=10.,T=8.,ts=4.,t=0.,ttan=0.)
PARAMS=[
 ("U","U₀","V",1.,30.,.5,1),("L","L","H",.1,200.,.1,1),
 ("Rs","Rₛₚ","Ω",1.,100.,.5,1),("R2","R₂","Ω",1.,1000.,1.,1),
 ("T","T","s",.1,60.,.1,2),("ts","tₛ","s",.01,60.,.1,2)]
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def f(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    return fmt(v,digits).rstrip("0").rstrip(",") if digits else fmt(v,0)
def taus(p):return p["L"]/p["Rs"],p["L"]/(p["Rs"]+p["R2"])
def model(p,t,mode,phase=None):
    """I_Sp and I_2 positive from upper to lower node.
    U_ind is the oriented emf in direction of I_Sp (NOT terminal voltage).
    U_Sp is the passive voltage drop from upper to lower node.
    """
    t=np.asarray(t,dtype=float);U=p["U"];L=p["L"];Rs=p["Rs"];R2=p["R2"];tau1,tau2=taus(p);imax=U/Rs
    if mode==ON:
        on=np.ones_like(t,dtype=bool);elapsed=t;i0=imax
    elif mode==OFF:
        on=np.zeros_like(t,dtype=bool);elapsed=t;i0=imax
    else:
        on=t<p["ts"] if phase is None else np.full_like(t,phase,dtype=bool)
        elapsed=np.maximum(0,t-p["ts"]);i0=imax*(-np.expm1(-p["ts"]/tau1))
    I=np.where(on,imax*(-np.expm1(-t/tau1)),i0*np.exp(-elapsed/tau2))
    dI=np.where(on,U/L*np.exp(-t/tau1),-I/tau2)
    I2=np.where(on,U/R2,-I)
    Uind=-L*dI;UR=Rs*I;Usp=UR-Uind;Us=np.where(on,U,0.)
    return dict(I=I,I2=I2,dI=dI,Uind=Uind,UR=UR,Usp=Usp,Us=Us,on=on,E=.5*L*I*I)
def trace(p,mode,end):
    """Include samples on both sides of the discontinuity, without inventing a ramp."""
    end=max(0.,min(p["T"],end));tau1,tau2=taus(p)
    def interval(a,b,tau,phase):
        delta=b-a
        if delta<=0:t=np.array([a])
        else:
            uniform=np.linspace(a,b,600)
            dense=a+np.linspace(0,min(delta,8*tau),350)
            t=np.unique(np.r_[uniform,dense,a,b])
        return t,model(p,t,mode,phase)
    if mode==BOTH and end>=p["ts"]:
        a,x=interval(0,p["ts"],tau1,True);b,y=interval(p["ts"],end,tau2,False)
        return np.r_[a,b],{k:np.r_[x[k],y[k]] for k in x}
    return interval(0,end,tau2 if mode==OFF else tau1,True if mode==BOTH else None)
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=9)
def line(ax,a,b,c=INK,lw=2.2,**kw):
    ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=GREEN,scale=12):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=scale,lw=1.9,color=c,zorder=6))
def resistor(ax,x,y,h=1.05,w=.48):
    ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,fill=False,ec=INK,lw=2))
def circuit(ax,p,r,mode):
    title(ax,"Schaltung");ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off")
    left,mid,right,top,bot=1.5,5.5,9.25,6.6,1.35
    on=bool(r["on"])
    # source with long positive plate and short negative plate
    line(ax,(left,bot),(left,3.8));line(ax,(left,4.35),(left,top))
    line(ax,(left-.36,4.35),(left+.36,4.35),lw=2.5);line(ax,(left-.23,3.8),(left+.23,3.8),lw=2.5)
    ax.text(left-.64,4.35,"+",color=RED,ha="center",va="center",fontsize=13);ax.text(left-.64,3.8,"−",color=BLUE,ha="center",va="center",fontsize=13)
    ax.text(left+.56,3.0,r"$U_0$ = "+f(p["U"])+" V",color=INK,va="center",fontsize=10)
    # switch isolates ideal source; parallel branches always remain linked.
    a,b=2.65,4.05
    line(ax,(left,top),(a,top));line(ax,(b,top),(right,top))
    ax.plot([a,b],[top,top],"o",ms=5,color=INK,zorder=5)
    line(ax,(a,top),(b,top if on else top+.68))
    ax.text((a+b)/2,top+1.06,"S geschlossen" if on else "S offen",ha="center",color=INK,fontsize=10)
    line(ax,(left,bot),(right,bot))
    # resistor only branch
    resistor(ax,mid,4.0);line(ax,(mid,top),(mid,4.525));line(ax,(mid,3.475),(mid,bot))
    ax.text(mid-.43,4.0,r"$R_2$ = "+f(p["R2"])+r" $\Omega$",ha="right",va="center",fontsize=10,color=INK)
    # coil equivalent, series Rs and ideal L (arc bulges to right)
    resistor(ax,right,5.02,.92);line(ax,(right,top),(right,5.48));line(ax,(right,4.56),(right,4.13))
    ax.text(right+.44,5.02,r"$R_{\mathrm{Sp}}$" + "\n"+f(p["Rs"])+r" $\Omega$",ha="left",va="center",fontsize=10,color=INK)
    for i in range(5):
        yy=4.13-(i+.5)*.44
        ax.add_patch(Arc((right,yy),.7,.44,theta1=-90,theta2=90,ec=INK,lw=2))
    line(ax,(right,1.93),(right,bot))
    ax.text(right+.61,3.02,r"$L$ = "+f(p["L"])+" H",ha="left",va="center",fontsize=10,color=INK)
    ax.plot([mid,mid],[top,bot],"o",color=INK,ms=5)
    # current arrows in wires, not over component symbols
    if abs(r["I"])>1e-8:
        arrow(ax,(right,6.4),(right,5.67),BLUE)
        ax.text(right+.23,6.13,r"$I_{\mathrm{Sp}}$",ha="left",va="center",color=BLUE,fontsize=10)
    if abs(r["I2"])>1e-8:
        s=np.sign(r["I2"]);arrow(ax,(mid,5.42+.4*s),(mid,5.42-.4*s),ORANGE)
        ax.text(mid+.23,5.42,r"$I_2$",ha="left",va="center",color=ORANGE,fontsize=10)
    if on:
        arrow(ax,(4.35,top),(5.16,top),GREEN)
        arrow(ax,(3.0,bot),(2.15,bot),GREEN)
    else:
        if r["I"]>1e-8:
            arrow(ax,(6.4,top),(7.5,top),GREEN);arrow(ax,(8.2,bot),(7.1,bot),GREEN)
    # oriented induced electromotive force: opposing or sustaining conventional current.
    ind=float(r["Uind"])
    if abs(ind)>1e-7:
        sg=np.sign(ind);arrow(ax,(right-.85,3.05+.71*sg),(right-.85,3.05-.71*sg),PURPLE)
        ax.text(right-1.10,3.05,r"$U_{\mathrm{ind}}$",ha="right",va="center",color=PURPLE,fontsize=10)
    ax.text(.55,.65,"Einschaltstromkreis: beide Zweige an der Quelle" if on else "Ausschaltstromkreis: Spule und Widerstand in Reihe",fontsize=9,color=GREY,ha="left")
def draw(fig,p,mode,show_tangent=False,show_volt=True):
    fig.clear();fig.set_facecolor("white");t=p["t"];r=model(p,t,mode);ta,full=trace(p,mode,p["T"]);tv,v=trace(p,mode,t)
    gs=fig.add_gridspec(1,2,left=.035,right=.98,bottom=.07,top=.93,width_ratios=[1,1.2],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.05,1],hspace=.17);circuit(fig.add_subplot(lg[0]),p,r,mode)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Momentanwerte")
    tau1,tau2=taus(p);tau=tau1 if r["on"] else tau2
    rows=[(r"$I_{\mathrm{Sp}}$",f(float(r["I"])*1000)+" mA",BLUE),(r"$I_2$",f(float(r["I2"])*1000)+" mA",ORANGE),
          (r"$\mathrm{d}I_{\mathrm{Sp}}/\mathrm{d}t$",f(float(r["dI"])*1000)+" mA/s",INK),
          (r"$U_{\mathrm{ind}}$",f(float(r["Uind"]))+" V",PURPLE),(r"$U_{R_{\mathrm{Sp}}}$",f(float(r["UR"]))+" V",RED),
          (r"$U_{\mathrm{Sp}}$ (Klemmenspannung)",f(float(r["Usp"]))+" V",GREEN),
          (r"$\tau_{\mathrm{ein}}=L/R_{\mathrm{Sp}}$",f(tau1)+" s",INK),(r"$\tau_{\mathrm{aus}}=L/(R_{\mathrm{Sp}}+R_2)$",f(tau2)+" s",INK)]
    for i,(label,val,c) in enumerate(rows):
        yy=.98-i*.089;info.text(.01,yy,label,va="center",fontsize=10,color=c);info.text(.99,yy,val,va="center",ha="right",fontsize=10,color=c);info.axhline(yy-.044,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
    info.text(.01,.23,r"$U_{\mathrm{ind}}=-L\,\dfrac{\mathrm{d}I_{\mathrm{Sp}}}{\mathrm{d}t}$",fontsize=13,color=PURPLE,va="center")
    info.text(.01,.065,r"$L=\dfrac{U_0-R_{\mathrm{Sp}}I_{\mathrm{Sp}}}{\mathrm{d}I_{\mathrm{Sp}}/\mathrm{d}t}$" if r["on"] else r"$L=\dfrac{-(R_{\mathrm{Sp}}+R_2)I_{\mathrm{Sp}}}{\mathrm{d}I_{\mathrm{Sp}}/\mathrm{d}t}$",fontsize=12,color=INK,va="center")
    rg=gs[1].subgridspec(2,1,hspace=.46);a=fig.add_subplot(rg[0]);b=fig.add_subplot(rg[1]);axes=[a,b]
    def prepare(ax,head,ylabel,keys,fac,positive=False):
        title(ax,head);vals=np.concatenate([full[k]*fac for k in keys]);lo=min(0.,float(vals.min()));hi=max(0.,float(vals.max()));span=max(hi-lo,.01)
        ax.set(xlim=(0,p["T"]),ylim=(lo-.10*span,hi+.18*span),xlabel=r"$t$ / s",ylabel=ylabel)
        ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#aab9c4",lw=.85);ax.spines[["top","right"]].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(5));form=FuncFormatter(lambda val,pos:f(val))
        ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form);ax.tick_params(labelsize=9);ax.axvline(t,color=GREY,ls=":",lw=1)
        if mode==BOTH:ax.axvline(p["ts"],color="#a4b4bc",ls="--",lw=1)
    prepare(a,"Stromstärken",r"$I$ / mA",["I","I2"],1000)
    for key,c,lab in [("I",BLUE,r"$I_{\mathrm{Sp}}$"),("I2",ORANGE,r"$I_2$")]:
        a.plot(tv,v[key]*1000,color=c,lw=2.1,label=lab);a.plot(t,float(r[key])*1000,"o",color=c,ms=5,zorder=7)
    ttan=p.get("ttan",0.)
    if show_tangent and ttan<=t+1e-10:
        rt=model(p,ttan,mode)
        slope=float(rt["dI"])*1000;y=float(rt["I"])*1000
        a.plot(ttan,y,"o",color=PURPLE,ms=7,zorder=8,mec="white",mew=.7,label=r"Tangentenpunkt")
        phase="Einschalten" if rt["on"] else "Ausschalten"
        if mode==BOTH and abs(ttan-p["ts"])<1e-10:phase+=" (rechtsseitig)"
        a.text(.0,-.20,r"$t_\mathrm{T}$ = "+f(ttan)+" s,  "+r"$I_\mathrm{Sp}(t_\mathrm{T})$ = "+f(y)+" mA,  "+r"$\mathrm{d}I_\mathrm{Sp}/\mathrm{d}t$ = "+f(slope)+" mA/s",
               transform=a.transAxes,color=PURPLE,fontsize=9,va="top")
        # choose a one-sided triangle with constrained vertical rise and duration
        lo,hi=a.get_ylim();dt=min(.25*p["T"],.65*(hi-lo)/max(abs(slope),1e-15))
        phase_lo=p["ts"] if mode==BOTH and not rt["on"] else 0.
        phase_hi=p["ts"] if mode==BOTH and rt["on"] else p["T"]
        # Select the longer visible tangent segment in the same switching phase.
        def allowed(sign,space):
            dy=sign*slope
            limit=(hi-y)/dy if dy>0 else (lo-y)/dy if dy<0 else float("inf")
            return max(0.,min(dt,space,.90*limit))
        dr=allowed(1,phase_hi-ttan);dl=allowed(-1,ttan-phase_lo)
        sign=1 if dr>=dl else -1
        dt=dr if sign>0 else dl
        if dt>1e-10:
            xx=ttan+sign*dt;yy=y+slope*sign*dt
            a.plot([ttan,xx],[y,yy],color=PURPLE,ls="--",lw=1.6,label="Tangente")
            a.plot([ttan,xx,xx],[y,y,yy],color=PURPLE,ls=":",lw=1.5)
            # Symbols outside the legs; numbers in the separate evaluation row.
            dy=yy-y;vert=-1 if dy>=0 else 1
            if (vert<0 and y>lo+.065*(hi-lo)) or (vert>0 and y<hi-.065*(hi-lo)):
                a.annotate(r"$\Delta t$",((ttan+xx)/2,y),xytext=(0,5*vert),textcoords="offset points",ha="center",va="top" if vert<0 else "bottom",color=PURPLE,fontsize=9,clip_on=True)
            if abs(dy)>.045*(hi-lo) and ((sign<0 and xx>.07*p["T"]) or (sign>0 and xx<.93*p["T"])):
                a.annotate(r"$\Delta I$",(xx,(y+yy)/2),xytext=(6*sign,0),textcoords="offset points",ha="left" if sign>0 else "right",va="center",color=PURPLE,fontsize=9,clip_on=True)
            phase+="  ·  "+r"$\Delta t$ = "+f(dt)+" s,  "+r"$\Delta I$ = "+f(slope*dt)+" mA"
        a.text(.0,-.27,phase,transform=a.transAxes,color=PURPLE,fontsize=9,va="top")
    elif show_tangent:
        a.text(.0,-.20,"Tangentenpunkt: "+f(ttan)+" s (noch nicht erreicht)",transform=a.transAxes,color=PURPLE,fontsize=9,va="top")
    a.legend(loc="best",fontsize=9)
    keys=["Uind","Usp","UR"] if show_volt else ["Uind"]
    prepare(b,"Spannungen",r"$U$ / V",keys,1)
    for key,c,lab in [("Uind",PURPLE,r"$U_{\mathrm{ind}}$"),("Usp",GREEN,r"$U_{\mathrm{Sp}}$"),("UR",RED,r"$U_{R_{\mathrm{Sp}}}$")]:
        if key in keys:b.plot(tv,v[key],color=c,lw=2.1,label=lab);b.plot(t,float(r[key]),"o",color=c,ms=5,zorder=7)
    b.legend(loc="best",fontsize=9)
    return axes

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Selbstinduktion beim Ein- und Ausschalten");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Selbstinduktion beim Ein- und Ausschalten",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Reale Spule parallel zu einem ohmschen Widerstand").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();mode=tk.StringVar(value=ON);tan=tk.BooleanVar(value=False);volt=tk.BooleanVar(value=True);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;updating=False;timer=None
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,mode.get(),tan.get(),volt.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def limits(k):
        if k in ("t","ttan"):return 0.,p["T"]
        if k=="ts":return .01,max(.01,p["T"]-.01)
        a=next(x for x in PARAMS if x[0]==k);return a[3],a[4]
    def digits(k):return 3 if k in ("t","ttan") else next(x[-1] for x in PARAMS if x[0]==k)
    def sync(keys):
        nonlocal updating
        updating=True
        for k in keys:
            frame,scale,sv,num=controls[k];lo,hi=limits(k);scale.configure(from_=lo,to=hi);scale.set(p[k]);sv.set(fmt(p[k],digits(k)))
        updating=False
    def set_time(v):
        p["t"]=max(0.,min(p["T"],v));sync(("t",));schedule()
    def set_tangent(v):
        p["ttan"]=max(0.,min(p["T"],v));sync(("ttan",));schedule()
    def change(k,v,from_scale=False):
        if updating:return
        if k=="ttan":set_tangent(v);return
        stop()
        if k=="t":set_time(v);return
        a=next(a for a in PARAMS if a[0]==k);lo,hi=limits(k)
        if from_scale:v=round(v/a[5])*a[5]
        v=max(lo,min(hi,v))
        if p[k]!=v:
            p[k]=v;p["t"]=0.
            p["ts"]=max(.01,min(p["ts"],p["T"]-.01));p["ttan"]=min(p["ttan"],p["T"])
        sync((k,"t","ts","ttan"));schedule()
    def control(parent,k,lab,unit):
        lo,hi=limits(k);frame=ttk.Frame(parent);frame.pack(fill="x",pady=2);top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=lab,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[k],digits(k)));num=ttk.Entry(top,textvariable=sv,width=8,justify="right");num.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[k]=(frame,scale,sv,num)
        scale.set(p[k]);scale.configure(command=lambda val:change(k,float(val),True))
        def confirm(e=None):
            low,high=limits(k)
            try:v=float(sv.get().strip().replace(",","."))
            except ValueError:v=float("nan")
            if not math.isfinite(v) or not low-.0005<=v<=high+.0005:sv.set(fmt(p[k],digits(k)));return
            if abs(v-p[k])>.0005:change(k,v)
        num.bind("<Return>",confirm);num.bind("<FocusOut>",confirm)
    def param(parent,k,desc):
        ttk.Label(parent,text=desc).pack(anchor="w",pady=(2,0));a=next(a for a in PARAMS if a[0]==k);control(parent,k,a[1],a[2])
    def section(s):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w",pady=(3,3))
    box=ttk.Combobox(panel,textvariable=mode,values=(ON,OFF,BOTH),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:changed())
    ttk.Label(panel,text="Beim Ausschalten startet die Spule im stationären Zustand.",wraplength=275,foreground=GREY).pack(anchor="w",pady=3)
    section("Messung und Wiedergabe");buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=4)
    play=ttk.Button(buttons,text="Start",command=lambda:toggle());play.pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(buttons,text="Anfang",command=lambda:rewind()).pack(side="left",expand=True,fill="x")
    control(panel,"t","t","s");ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    def tangent_ui():
        _,scale,_,num=controls["ttan"]
        state="normal" if tan.get() else "disabled"
        scale.configure(state=state);num.configure(state=state);schedule()
    ttk.Checkbutton(panel,text="Tangente mit Steigungsdreieck",variable=tan,command=tangent_ui).pack(anchor="w",pady=3)
    ttk.Label(panel,text="Tangentenpunkt (unabhängig von t)").pack(anchor="w")
    control(panel,"ttan","tₜ","s")
    ttk.Label(panel,text="Tangente aktiv: Punkt im Stromdiagramm auswählen oder ziehen.",wraplength=275,foreground=GREY).pack(anchor="w")
    ttk.Checkbutton(panel,text="Weitere Spannungen anzeigen",variable=volt,command=schedule).pack(anchor="w",pady=2)
    section("Schaltung");param(panel,"U","Quellenspannung");param(panel,"L","Induktivität");param(panel,"Rs","Ohmscher Spulenwiderstand");param(panel,"R2","Parallelwiderstand")
    section("Zeit");param(panel,"T","Messdauer")
    sw_frame=ttk.Frame(panel);sw_frame.pack(fill="x");param(sw_frame,"ts","Zeitpunkt des Ausschaltens")
    ttk.Button(panel,text="Zurücksetzen",command=lambda:reset()).pack(fill="x",pady=7)
    ttk.Label(panel,text="Messzeitpunkt: im Spannungsdiagramm anklicken oder ziehen. Positive Ströme: vom oberen zum unteren Knoten.",wraplength=275,foreground=GREY).pack(anchor="w",pady=4)
    def wave_ui():
        if mode.get()==BOTH:
            if not sw_frame.winfo_manager():sw_frame.pack(fill="x",before=panel.winfo_children()[-2])
        else:sw_frame.pack_forget()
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
        if t>=p["T"]:stop()
        else:timer=root.after(40,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if p["t"]>=p["T"]-1e-8:set_time(0.)
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(40,tick)
    def changed():stop();wave_ui();set_time(0.)
    def reset():
        stop();p.update(DEFAULT);mode.set(ON);tan.set(False);volt.set(True);speed.set("1,0");sync(controls);wave_ui();tangent_ui();schedule()
    def press(e):
        nonlocal drag
        if e.inaxes not in axes or e.xdata is None or e.button!=1:return
        if tan.get() and e.inaxes==axes[0]:
            drag="tangent";set_tangent(min(p["t"],e.xdata))
        else:
            stop();drag="time";set_time(e.xdata)
    def move(e):
        if drag=="tangent" and e.inaxes==axes[0] and e.xdata is not None:set_tangent(min(p["t"],e.xdata))
        elif drag=="time" and e.inaxes in axes and e.xdata is not None:set_time(e.xdata)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    wave_ui();sync(controls);tangent_ui();refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_on(self):
        p=DEFAULT;r=model(p,0,ON);self.assertEqual(r["I"],0);self.assertEqual(r["Uind"],-p["U"]);self.assertAlmostEqual(r["dI"],p["U"]/p["L"])
        z=model(p,taus(p)[0],ON);self.assertAlmostEqual(z["I"],p["U"]/p["Rs"]*(1-math.exp(-1)))
    def test_off(self):
        p=DEFAULT;r=model(p,0,OFF);self.assertAlmostEqual(r["I"],p["U"]/p["Rs"]);self.assertAlmostEqual(r["I2"],-r["I"]);self.assertAlmostEqual(r["Uind"],r["I"]*(p["Rs"]+p["R2"]))
        z=model(p,taus(p)[1],OFF);self.assertAlmostEqual(z["I"],r["I"]/math.e)
    def test_kirchhoff(self):
        p=DEFAULT;t=np.linspace(0,p["T"],101)
        for m in (ON,OFF,BOTH):
            z=model(p,t,m);np.testing.assert_allclose(z["Usp"],p["R2"]*z["I2"],atol=1e-12);np.testing.assert_allclose(z["Uind"],-p["L"]*z["dI"])
    def test_switch(self):
        p=DEFAULT;a=model(p,p["ts"],BOTH,True);b=model(p,p["ts"],BOTH,False);self.assertAlmostEqual(a["I"],b["I"]);self.assertAlmostEqual(a["E"],b["E"]);self.assertLess(a["Uind"],0);self.assertGreater(b["Uind"],0)
        t,z=trace(p,BOTH,p["T"]);ix=np.flatnonzero(t==p["ts"]);self.assertEqual(len(ix),2);self.assertAlmostEqual(z["I"][ix[0]],z["I"][ix[1]])
    def test_resistance(self):
        p=DEFAULT;a=model(p,0,ON);b=model(dict(p,R2=100),0,ON);self.assertEqual(a["dI"],b["dI"])
        a=model(p,0,OFF);b=model(dict(p,R2=100),0,OFF);self.assertGreater(b["Uind"],a["Uind"]);self.assertLess(taus(dict(p,R2=100))[1],taus(p)[1])
    def test_r_sp(self):
        p=DEFAULT;b=dict(p,Rs=20.);self.assertEqual(model(p,0,ON)["dI"],model(b,0,ON)["dI"]);self.assertLess(taus(b)[0],taus(p)[0]);self.assertLess(model(b,100,ON)["I"],model(p,100,ON)["I"])
    def test_energy(self):
        p=DEFAULT;t=np.linspace(0,20,10001);z=model(p,t,OFF);power=(p["Rs"]+p["R2"])*z["I"]**2
        integ=np.trapezoid if hasattr(np,"trapezoid") else np.trapz;self.assertAlmostEqual(float(integ(power,t)),float(z["E"][0]-z["E"][-1]),delta=1e-5)
    def test_trace(self):
        p=DEFAULT
        for m in (ON,OFF,BOTH):
            t,z=trace(p,m,1.3);self.assertAlmostEqual(t[-1],1.3);self.assertTrue(np.all(t<=1.3));self.assertTrue(np.all(np.diff(t)>=0))
    def test_fixed_tangent(self):
        fig=Figure(figsize=(11,7.5));p=dict(DEFAULT,t=3.,ttan=1.)
        for t in (3.,5.):
            p["t"]=t;a,_=draw(fig,p,ON,True,True)
            point=next(l for l in a.lines if l.get_label()=="Tangentenpunkt")
            self.assertAlmostEqual(float(point.get_xdata()[0]),1.)
            self.assertAlmostEqual(float(point.get_ydata()[0]),float(model(p,1.,ON)["I"])*1000)
        p["t"]=.5;a,_=draw(fig,p,ON,True,True)
        self.assertFalse(any(l.get_label()=="Tangentenpunkt" for l in a.lines))
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,7.5));c=FigureCanvasAgg(fig)
        for m in (ON,OFF,BOTH):
            p=dict(DEFAULT,t=4.3,ttan=2.);draw(fig,p,m,True,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

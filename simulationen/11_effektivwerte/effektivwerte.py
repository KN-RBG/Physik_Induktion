#!/usr/bin/env python3
"""Effektivwerte bei Wechselstrom, Kursstufe 3.9.
Python 3, numpy, matplotlib, tkinter. --test prüft Modell und Darstellung.
Ideale ohmsche Verbraucher, Helligkeit schematisch aus mittlerer Leistung.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle
from matplotlib.ticker import FuncFormatter, MaxNLocator
BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; PURPLE="#805ca4"; ORANGE="#b97536"; INK="#253946"; GREY="#7a8791"
SIN="Sinus"; RECT="Rechteck"; SAW="Sägezahn"; TRI="Dreieck"
WAVES=(SIN,RECT,SAW,TRI)
DEFAULT=dict(Uhat=6.4,Udc=6.4,R=10.,f=1.,cycles=2.,t=0.)
PARAMS=[
 ("Uhat","Û","V","Scheitelspannung",0.,30.,.1,2),
 ("Udc","U=","V","Gleichspannung",0.,30.,.1,2),
 ("R","R","Ω","Widerstand je Lampe",5.,200.,1.,1),
 ("f","f","Hz","Frequenz",.2,5.,.05,2),
 ("cycles","N","","Anzahl der Perioden",1.,4.,1.,0)]
FACTORS={SIN:1/math.sqrt(2),RECT:1.,SAW:1/math.sqrt(3),TRI:1/math.sqrt(3)}
def fmt(x,d):return f"{x:.{d}f}".replace(".",",")
def num(x,prec=2):
    if abs(x)<1e-12:return "0"
    digits=max(prec,min(9,2-int(math.floor(math.log10(abs(x))))))
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".",",")
def wave(q,kind):
    q=np.mod(np.asarray(q,dtype=float),1.)
    if kind==SIN:return np.sin(2*math.pi*q)
    if kind==RECT:return np.where(q<.5,1.,-1.)
    if kind==SAW:return 2*q-1.
    return 1-4*np.abs(q-.5)
def model(p,t,kind):
    t=np.asarray(t,dtype=float);u=p["Uhat"]*wave(t*p["f"],kind);i=u/p["R"];power=u*i
    eff=p["Uhat"]*FACTORS[kind];pavg=eff**2/p["R"];pdc=p["Udc"]**2/p["R"]
    return dict(U=u,I=i,P=power,Ueff=eff,Ieff=eff/p["R"],Pavg=pavg,Pdc=pdc,Idc=p["Udc"]/p["R"],T=1/p["f"])
def first_energy(p,t,kind):
    """Integral of P from zero to min(t,T), analytically."""
    q=float(np.clip(t*p["f"],0,1))
    if kind==SIN:F=q/2-math.sin(4*math.pi*q)/(8*math.pi)
    elif kind==RECT:F=q
    elif kind==SAW:F=q-2*q*q+4*q**3/3
    else:
        def g(x):return x-4*x*x+(16/3)*x**3
        F=g(q) if q<=.5 else 1/6+g(q-.5)
    return p["Uhat"]**2/(p["R"]*p["f"])*F
def trace(p,t,kind):
    end=p["cycles"]/p["f"];t=min(end,max(0,t));ts=np.linspace(0,t,max(2,int(1000*t/end)+2))
    if kind in (RECT,SAW,TRI):
        # Include both sides of waveform jumps (plot vertical transition).
        qmax=t*p["f"];step=.5 if kind in (RECT,TRI) else 1
        jumps=np.arange(step,qmax+1e-10,step)/p["f"]
        delta=1e-9/p["f"]
        ts=np.unique(np.r_[ts,np.clip(jumps-delta,0,t),np.clip(jumps,0,t),np.clip(jumps+delta,0,t)])
    return ts,model(p,ts,kind)
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=7)
def line(ax,a,b,c=INK,lw=2,**kw):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def text(ax,x,y,s,c=INK,**kw):ax.text(x,y,s,color=c,fontsize=10,**kw)
def circuit(ax,p,r,ac,compare):
    ax.set(xlim=(0,7.6),ylim=(0,6.8),aspect="equal");ax.axis("off")
    c=BLUE if ac else GREEN;power=r["Pavg"] if ac else r["Pdc"];frac=power/compare if compare>0 else 0
    left,right,top,bottom=1.1,6.4,5.1,1.9;mid=(top+bottom)/2
    text(ax,3.8,6.45,"Wechselspannung" if ac else "Gleichspannung",c,ha="center",fontweight="bold")
    line(ax,(left,top),(right,top));line(ax,(left,bottom),(right,bottom))
    if ac:
        line(ax,(left,top),(left,mid+.51));line(ax,(left,mid-.51),(left,bottom))
        ax.add_patch(Circle((left,mid),.51,fc="white",ec=INK,lw=1.7))
        z=np.linspace(-math.pi,math.pi,80);ax.plot(left+z*.10,mid+.19*np.sin(z),c=BLUE,lw=1.5)
        text(ax,left+.69,mid+.44,r"$\hat U$ = "+num(p["Uhat"])+" V",c,va="center")
    else:
        line(ax,(left,top),(left,mid+.17));line(ax,(left,mid-.17),(left,bottom))
        line(ax,(left-.42,mid+.17),(left+.42,mid+.17),lw=2.2);line(ax,(left-.25,mid-.17),(left+.25,mid-.17),lw=2.2)
        text(ax,left-.60,mid+.31,"+",RED,va="center",ha="center");text(ax,left-.60,mid-.31,"−",BLUE,va="center",ha="center")
        text(ax,left+.69,mid+.44,r"$U_{=}$ = "+num(p["Udc"])+" V",c,va="center")
    # Symbol and brightness based on steady-state mean power, not instant power.
    line(ax,(right,top),(right,mid+.55));line(ax,(right,mid-.55),(right,bottom))
    ax.add_patch(Circle((right,mid),.78,fc="#f6ce70",ec="none",alpha=.32*frac,zorder=1))
    shade=(1-.05*frac,1-.23*frac,1-.73*frac)
    ax.add_patch(Circle((right,mid),.55,fc=shade,ec=INK,lw=1.8,zorder=2))
    line(ax,(right-.36,mid-.36),(right+.36,mid+.36),zorder=3);line(ax,(right-.36,mid+.36),(right+.36,mid-.36),zorder=3)
    text(ax,right-.73,mid+.95,r"$R$ = "+num(p["R"])+" Ω",INK,ha="right")
    # Same reference power for both bars; the larger mean is 100%.
    ax.add_patch(Rectangle((1.1,.69),5.3,.32,fc="#f1f5f7",ec="#9eafba",lw=.8))
    ax.add_patch(Rectangle((1.1,.69),5.3*frac,.32,fc=ORANGE,ec="none"))
    text(ax,3.75,.15,"relative mittlere Leistung",GREY,ha="center")
def rowtable(ax,p,r,kind,show,shade):
    title(ax,"Momentanwerte und Leistungsvergleich");ax.axis("off")
    rows=[(r"$U(t)$",num(float(r["U"]))+" V",BLUE),
          (r"$I(t)$",num(float(r["I"])*1000)+" mA",BLUE),
          (r"$P(t)$",num(float(r["P"]))+" W",ORANGE),
          (r"$I_{=}$",num(r["Idc"]*1000)+" mA",GREEN),
          (r"$P_{=}$",num(r["Pdc"])+" W",GREEN)]
    if show:rows.extend([(r"$\overline{P}_{\sim}$",num(r["Pavg"])+" W",PURPLE),
                         (r"$U_{\mathrm{eff}}$",num(r["Ueff"])+" V",BLUE),
                         (r"$I_{\mathrm{eff}}$",num(r["Ieff"]*1000)+" mA",BLUE)])
    if shade:rows.append((r"$W=\int_0^{\min(t,T)} P\,\mathrm{d}t$",num(first_energy(p,p["t"],kind))+" J",ORANGE))
    for k,(lab,val,c) in enumerate(rows):
        yy=.965-k*.074;ax.text(.01,yy,lab,va="center",fontsize=10,color=c);ax.text(.99,yy,val,va="center",ha="right",fontsize=10,color=c);ax.axhline(yy-.036,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
    if r["Pavg"]==r["Pdc"]==0:comparison="Beide Lampen aus"
    elif abs(r["Pavg"]-r["Pdc"])<=.005*max(r["Pavg"],r["Pdc"]):comparison="Annähernd gleiche Helligkeit"
    else:comparison=("Wechselspannungs-" if r["Pavg"]>r["Pdc"] else "Gleichspannungs-")+"Lampe heller"
    comp_y=.29 if show else .965-len(rows)*.074-.06
    ax.text(.01,comp_y,comparison,fontsize=11,color=INK,fontweight="bold",va="center")
    if show:
        factors={SIN:r"\dfrac{\hat U}{\sqrt{2}}",RECT:r"\hat U",SAW:r"\dfrac{\hat U}{\sqrt{3}}",TRI:r"\dfrac{\hat U}{\sqrt{3}}"}
        ax.text(.01,.17,r"$\overline{P}_{\sim}=\dfrac{W(T)}{T}=\dfrac{U_{\mathrm{eff}}^2}{R}$",fontsize=12,color=BLUE,va="center")
        ax.text(.01,.015,r"$U_{\mathrm{eff}}=\sqrt{\dfrac{1}{T}\,\int_0^T U^2(t)\,\mathrm{d}t}="+factors[kind]+"$",fontsize=11,color=PURPLE,va="center")
    else:ax.text(.01,comp_y-.13,"Stelle die Gleichspannung so ein, dass beide\nLampen gleich hell erscheinen.",fontsize=10,color=GREY,va="center")
def plot_axes(ax,p,r,kind,show,shade,power):
    t=p["t"];end=p["cycles"]/p["f"];ts,data=trace(p,t,kind)
    title(ax,"Momentanleistung und mittlere Leistung" if power else "Gleich- und Wechselspannung")
    peak=p["Uhat"]**2/p["R"] if power else p["Uhat"];dc=r["Pdc"] if power else p["Udc"]
    m=max(1e-3,peak,dc);ax.set(xlim=(0,end),ylim=(0,1.34*m) if power else (-1.34*m,1.34*m),xlabel=r"$t$ / s",ylabel=r"$P$ / W" if power else r"$U$ / V")
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(7));ax.yaxis.set_major_locator(MaxNLocator(5));form=FuncFormatter(lambda v,i:num(v));ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form);ax.tick_params(labelsize=9)
    # Highlight first period only, and only the recorded part.
    if power and shade and t>0:
        tt,d=trace(p,min(t,r["T"]),kind);ax.fill_between(tt,0,d["P"],color=ORANGE,alpha=.19)
    if show and power:
        ax.axhline(r["Pavg"],color=PURPLE,ls="--",lw=1.5,label=r"$\overline{P}_{\sim}$")
        if shade and t>=r["T"] and r["Pavg"]>0:
            ax.add_patch(Rectangle((0,0),r["T"],r["Pavg"],fc="none",ec=PURPLE,lw=1.2,ls="--"))
    if t>=0:
        ax.plot(ts,data["P" if power else "U"],c=ORANGE if power else BLUE,lw=2,label=r"$P_{\sim}(t)$" if power else r"$U_{\sim}(t)$")
        ax.plot(ts,np.full_like(ts,dc),c=GREEN,lw=1.8,ls="--",label=r"$P_{=}$" if power else r"$U_{=}$")
    ax.plot(t,float(r["P" if power else "U"]),"o",c=ORANGE if power else BLUE,ms=5,zorder=6)
    ax.axvline(t,color=GREY,ls=":",lw=1)
    if shade and power:
        ax.axvline(r["T"],color=ORANGE,ls=":",lw=1);ax.text(r["T"],.88*ax.get_ylim()[1],"T",color=ORANGE,ha="right",va="top",fontsize=10)
    ax.legend(loc="upper right",fontsize=9,ncol=3,framealpha=.9)
def draw(fig,p,kind=SIN,show=False,shade=True):
    fig.clear();fig.set_facecolor("white");r=model(p,p["t"],kind)
    gs=fig.add_gridspec(1,2,left=.035,right=.975,bottom=.08,top=.92,wspace=.22,width_ratios=[1,1.15])
    lg=gs[0].subgridspec(2,1,height_ratios=[.85,1.15],hspace=.15)
    cir=lg[0].subgridspec(1,2,wspace=.03)
    compare=max(r["Pavg"],r["Pdc"]);circuit(fig.add_subplot(cir[0]),p,r,True,compare);circuit(fig.add_subplot(cir[1]),p,r,False,compare)
    rowtable(fig.add_subplot(lg[1]),p,r,kind,show,shade)
    rg=gs[1].subgridspec(2,1,hspace=.36);a=fig.add_subplot(rg[0]);b=fig.add_subplot(rg[1]);plot_axes(a,p,r,kind,show,shade,False);plot_axes(b,p,r,kind,show,shade,True)
    fig.text(.035,.968,"Zwei gleiche ohmsche Verbraucher – Vergleich über die mittlere Leistung",fontsize=12,color=INK,fontweight="bold")
    fig.text(.035,.025,"Helligkeit schematisch; gemeinsame Skala bezogen auf die größere mittlere Leistung. Keine reale Lampenkennlinie.",fontsize=9,color=GREY)
    return [a,b]
def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Effektivwerte bei Wechselstrom");root.geometry("1450x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    header=ttk.Frame(root,padding=(14,6));header.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(header,text="Effektivwerte bei Wechselstrom",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(header,text="Vergleich von Wechsel- und Gleichspannung am ohmschen Widerstand").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));wid=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(wid,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.8),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();kind=tk.StringVar(value=SIN);show=tk.BooleanVar(value=False);shade=tk.BooleanVar(value=True);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;timer=None;updating=False
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,kind.get(),show.get(),shade.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def end():return p["cycles"]/p["f"]
    def limits(k):return (0.,end()) if k=="t" else next((d[4],d[5]) for d in PARAMS if d[0]==k)
    def digits(k):return 3 if k=="t" else next(d[7] for d in PARAMS if d[0]==k)
    def sync(keys):
        nonlocal updating
        updating=True
        for k in keys:
            scale,sv=controls[k];lo,hi=limits(k);scale.configure(from_=lo,to=hi);scale.set(p[k]);sv.set(fmt(p[k],digits(k)))
        updating=False
    def set_time(v):
        p["t"]=min(end(),max(0.,v));sync(("t",));schedule()
    def change(k,v,from_scale=False):
        if updating:return
        stop()
        if k=="t":set_time(v);return
        d=next(x for x in PARAMS if x[0]==k);lo,hi=limits(k)
        if from_scale or k=="cycles":v=round(v/d[6])*d[6]
        v=min(hi,max(lo,v))
        if v!=p[k]:p[k]=v;p["t"]=0.
        sync((k,"t"));schedule()
    def section(s):ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    def control(k,label,unit,desc):
        if desc:ttk.Label(panel,text=desc).pack(anchor="w")
        frame=ttk.Frame(panel);frame.pack(fill="x",pady=(1,3));top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=label,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[k],digits(k)));numfield=ttk.Entry(top,textvariable=sv,width=8,justify="right");numfield.pack(side="right")
        lo,hi=limits(k);scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[k]=(scale,sv);scale.set(p[k]);scale.configure(command=lambda x:change(k,float(x),True))
        def confirm(e=None):
            low,high=limits(k)
            try:v=float(sv.get().strip().replace(",","."))
            except ValueError:v=float("nan")
            if not math.isfinite(v) or not low-.0005<=v<=high+.0005:sync((k,));return
            if abs(v-p[k])>.0005:change(k,v)
        numfield.bind("<Return>",confirm);numfield.bind("<FocusOut>",confirm)
    def stop():
        nonlocal playing,timer
        playing=False;play.configure(text="Start")
        if timer is not None:root.after_cancel(timer);timer=None
    def rewind():stop();set_time(0.)
    def tick():
        nonlocal last,timer
        timer=None
        if not playing:return
        now=time.monotonic();set_time(p["t"]+(now-last)*float(speed.get().replace(",",".")));last=now
        if p["t"]>=end():stop()
        else:timer=root.after(35,tick)
    def toggle():
        nonlocal playing,last,timer
        if playing:stop();return
        if p["t"]>=end()-1e-8:rewind()
        playing=True;last=time.monotonic();play.configure(text="Pause");timer=root.after(35,tick)
    def equal_peak():change("Udc",p["Uhat"])
    def equal_rms():change("Udc",p["Uhat"]*FACTORS[kind.get()])
    def reset():
        stop();p.update(DEFAULT);kind.set(SIN);show.set(False);shade.set(True);speed.set("1,0");sync(controls);schedule()
    section("Spannungsform")
    box=ttk.Combobox(panel,textvariable=kind,values=WAVES,state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:rewind())
    section("Messung und Wiedergabe");buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=3)
    play=ttk.Button(buttons,text="Start",command=toggle);play.pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(buttons,text="Anfang",command=rewind).pack(side="left",expand=True,fill="x")
    control("t","t","s","");ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w");ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    section("Darstellung")
    ttk.Checkbutton(panel,text="Mittelwert und Effektivwerte anzeigen",variable=show,command=schedule).pack(anchor="w",pady=2)
    ttk.Checkbutton(panel,text="Integralfläche der ersten Periode",variable=shade,command=schedule).pack(anchor="w",pady=2)
    section("Versuchsparameter")
    for k,lab,unit,desc,lo,hi,st,d in PARAMS:control(k,lab,unit,desc)
    ttk.Button(panel,text="Gleichspannung = Scheitelwert",command=equal_peak).pack(fill="x",pady=2)
    ttk.Button(panel,text="Gleichspannung = Effektivwert",command=equal_rms).pack(fill="x",pady=2)
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=5)
    def seek(e):
        if e.inaxes not in axes or e.xdata is None:return
        stop();set_time(e.xdata)
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in axes:drag=True;seek(e)
    def move(e):
        if drag:seek(e)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    sync(controls);refresh();root.mainloop()
class Tests(unittest.TestCase):
    def test_sine(self):
        p=DEFAULT;r=model(p,np.array([0,.25,.5,.75]),SIN)
        np.testing.assert_allclose(r["U"],p["Uhat"]*np.array([0,1,0,-1]),atol=1e-12)
        self.assertAlmostEqual(r["Ueff"],p["Uhat"]/math.sqrt(2))
        np.testing.assert_allclose(r["P"],r["U"]**2/p["R"])
    def test_all_rms(self):
        p=DEFAULT;ts=(np.arange(100000)+.5)/100000/p["f"]
        for k in WAVES:
            r=model(p,ts,k);self.assertAlmostEqual(np.mean(r["P"]),r["Pavg"],places=7)
            self.assertAlmostEqual(first_energy(p,r["T"],k),r["Pavg"]*r["T"],places=9)
    def test_integral_partial(self):
        p=DEFAULT
        for k in WAVES:
            for t in (.11,.5,.63,.94):
                ts=(np.arange(100000)+.5)*t/100000
                self.assertAlmostEqual(first_energy(p,t,k),np.mean(model(p,ts,k)["P"])*t,delta=2e-7)
    def test_match(self):
        p=DEFAULT
        for k in WAVES:
            q=dict(p,Udc=p["Uhat"]*FACTORS[k]);r=model(q,0,k);self.assertAlmostEqual(r["Pavg"],r["Pdc"])
    def test_frequency_R(self):
        for k in WAVES:
            r=model(DEFAULT,0,k);q=model(dict(DEFAULT,f=4,R=20),0,k);self.assertAlmostEqual(q["Ueff"],r["Ueff"]);self.assertAlmostEqual(q["Pavg"],r["Pavg"]/2)
    def test_zero(self):
        for k in WAVES:
            q=dict(DEFAULT,Uhat=0,Udc=0);r=model(q,.5,k);self.assertEqual(r["Pavg"],0);self.assertEqual(r["Pdc"],0);self.assertEqual(first_energy(q,1,k),0)
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,7.8));c=FigureCanvasAgg(fig)
        for k in WAVES:
            for show in (False,True):draw(fig,dict(DEFAULT,t=1.3),k,show,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

#!/usr/bin/env python3
"""Kursstufe, 3.10: R, C und L im Wechselstromkreis.
Python 3, NumPy, Matplotlib, Tkinter. --test: Modell- und Renderingtests.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle, Arc, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator

BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; ORANGE="#b97536"
INK="#253946"; GREY="#7a8791"; PURPLE="#805ca4"
R,C,L="Widerstand","Kondensator","Spule"
DEFAULT=dict(U=6.,f=100.,R=100.,C=15.,L=150.,RL=30.,N=2.,t=0.)
PARAMS=[
 ("U","Û","V","Scheitelspannung",0.,24.,.1,2),
 ("f","f","Hz","Frequenz",10.,1000.,1.,1),
 ("R","R","Ω","Ohmscher Widerstand",10.,500.,1.,1),
 ("C","C","µF","Kapazität",1.,100.,1.,1),
 ("L","L","mH","Induktivität",10.,500.,1.,1),
 ("RL","", "Ω","Wicklungswiderstand der Spule",0.,200.,1.,1),
 ("N","N","","Anzahl der Perioden",1.,4.,1.,0)]
def num(x,d=2):
    if abs(x)<1e-10:return "0"
    digits=max(d,min(8,2-int(math.floor(math.log10(abs(x))))))
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".",",") if digits else f"{x:.0f}"
def fmt(x,d):return f"{x:.{d}f}".replace(".",",")
def impedances(p,f,real=False):
    w=2*np.pi*np.asarray(f,dtype=float)
    return p["R"]+0*w,1/(w*p["C"]*1e-6),np.hypot(w*p["L"]*1e-3,p["RL"] if real else 0)
def model(p,t,kind,real=False):
    w=2*math.pi*p["f"];a=w*np.asarray(t,dtype=float)
    xc=1/(w*p["C"]*1e-6);xl=w*p["L"]*1e-3
    r=p["R"] if kind==R else p["RL"] if kind==L and real else 0.
    x=0. if kind==R else -xc if kind==C else xl
    z=math.hypot(r,x);phi=math.atan2(x,r);ihat=p["U"]/z
    u=p["U"]*np.sin(a);i=ihat*np.sin(a-phi)
    return dict(U=u,I=i,P=u*i,Z=z,phi=phi,ihat=ihat,xc=xc,xl=xl,r=r,
                Ueff=p["U"]/math.sqrt(2),Ieff=ihat/math.sqrt(2),
                Pavg=ihat**2*r/2,T=1/p["f"],omega=w)
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=8)
def line(ax,a,b,c=INK,lw=2,**kw):
    ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=INK,lw=2,**kw):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,color=c,lw=lw,**kw))
def circuit(ax,p,m,kind,real):
    title(ax,"Wechselstromkreis");ax.set(xlim=(0,8),ylim=(0,4.0),aspect="equal");ax.axis("off")
    l,r,b,t=1.1,6.8,.7,3.35;mid=(b+t)/2
    line(ax,(l,t),(r,t));line(ax,(l,b),(r,b))
    line(ax,(l,t),(l,mid+.47));line(ax,(l,mid-.47),(l,b))
    ax.add_patch(Circle((l,mid),.47,ec=INK,fc="white",lw=1.7))
    q=np.linspace(-np.pi,np.pi,80);ax.plot(l+.10*q,mid+.16*np.sin(q),color=BLUE,lw=1.6)
    ax.text(l+.63,mid,r"$U(t)$",color=BLUE,va="center",fontsize=11)
    if kind==R:
        line(ax,(r,t),(r,mid+.65));line(ax,(r,mid-.65),(r,b))
        ax.add_patch(Rectangle((r-.21,mid-.65),.42,1.3,ec=INK,fc="white",lw=1.8))
        label=r"$R$ = "+num(p["R"])+" Ω"
    elif kind==C:
        line(ax,(r,t),(r,mid+.13));line(ax,(r,mid-.13),(r,b))
        line(ax,(r-.48,mid+.13),(r+.48,mid+.13),lw=2.2);line(ax,(r-.48,mid-.13),(r+.48,mid-.13),lw=2.2)
        label=r"$C$ = "+num(p["C"])+" µF"
    else:
        y0=mid-.55 if not real else b+.15; y1=mid+.55 if not real else mid+.12
        line(ax,(r,b),(r,y0));line(ax,(r,y1),(r,t) if not real else (r,mid+.35))
        for n in range(4):
            q=np.linspace(0,np.pi,40);h=(y1-y0)/4
            ax.plot(r+.25*np.sin(q),y0+n*h+h*q/np.pi,color=INK,lw=1.8)
        if real:
            ax.add_patch(Rectangle((r-.17,mid+.35),.34,.62,ec=INK,fc="white",lw=1.6))
            line(ax,(r,mid+.97),(r,t))
            ax.text(r-.42,mid+.66,r"$R_\mathrm{L}$ = "+num(p["RL"])+" Ω",ha="right",va="center",fontsize=9,color=INK)
        label=r"$L$ = "+num(p["L"])+" mH"
    ax.text(r-.67,mid if kind!=L or not real else mid-.38,label,ha="right",va="center",fontsize=10,color=INK)
    if abs(float(m["I"]))>1e-10:
        x1,x2=(3.25,4.35) if m["I"]>0 else (4.35,3.25)
        arrow(ax,(x1,t),(x2,t),RED,lw=2.6)
    ax.text(3.8,t+.16,r"$I(t)$",color=RED,ha="center",va="bottom",fontsize=11)
def phasors(ax,p,m):
    title(ax,"Rotierendes Zeigerdiagramm")
    ax.set(xlim=(-1.5,1.5),ylim=(-1.36,1.36),aspect="equal");ax.axis("off")
    ax.add_patch(Circle((0,0),1,fill=False,edgecolor="#dce3e8",lw=1,ls="--"))
    line(ax,(-1.16,0),(1.16,0),GREY,.8);line(ax,(0,-1.13),(0,1.13),GREY,.8)
    a=m["omega"]*p["t"];phi=m["phi"];b=a-phi
    # Relative display scale: each phasor normalized to its own peak.
    u=np.array([np.cos(a),np.sin(a)]);i=np.array([np.cos(b),np.sin(b)])
    if p["U"]>0:
        arrow(ax,(0,0),u,BLUE,2.7,zorder=4)
        arrow(ax,(0,0),.82*i,RED,2.4,zorder=5)
        for v,c in ((u,BLUE),(.82*i,RED)):
            line(ax,v,(0,v[1]),c,.9,ls=":",alpha=.7)
        if abs(phi)>1e-8:
            ang=np.linspace(b,a,50);ax.plot(.36*np.cos(ang),.36*np.sin(ang),c=PURPLE,lw=1.6)
            aa=(a+b)/2;ax.text(.51*np.cos(aa),.51*np.sin(aa),r"$\varphi$",ha="center",va="center",color=PURPLE,fontsize=11)
    ax.text(-1.42,-1.22,r"$\hat U$",color=BLUE,fontsize=11,va="center")
    ax.text(-.92,-1.22,r"$\hat I$",color=RED,fontsize=11,va="center")
    ax.text(1.43,-1.22,"normiert",color=GREY,fontsize=9,ha="right",va="center")
def rows(ax,p,m,kind,real,show):
    title(ax,"Messwerte");ax.axis("off")
    phase=math.degrees(m["phi"])
    vals=[(r"$U(t)$",num(float(m["U"]))+" V",BLUE),
          (r"$I(t)$",num(float(m["I"])*1000)+" mA",RED),
          (r"$\hat I$",num(m["ihat"]*1000)+" mA",RED),
          (r"$\Delta t=t_I-t_U$",num(m["phi"]/m["omega"]*1000)+" ms",PURPLE)]
    if show:
        zlabel=r"$R$" if kind==R else r"$X_\mathrm{C}$" if kind==C else r"$Z_\mathrm{L}$" if real else r"$X_\mathrm{L}$"
        vals += [(zlabel,num(m["Z"])+" Ω",INK),(r"$\varphi=\varphi_U-\varphi_I$",num(phase)+"°",PURPLE)]
    for n,(label,value,c) in enumerate(vals):
        y=.96-n*.125
        ax.text(.01,y,label,color=c,fontsize=10,va="center");ax.text(.99,y,value,color=c,fontsize=10,ha="right",va="center")
        ax.axhline(y-.063,xmin=.01,xmax=.99,color="#e1e7eb",lw=.8)
    if show:
        formula={R:r"$R=\dfrac{\hat U}{\hat I}$",C:r"$X_\mathrm{C}=\dfrac{1}{2\pi\,f\,C}$",
                 L:r"$Z_\mathrm{L}=\sqrt{R_\mathrm{L}^2+(2\pi\,f\,L)^2}$" if real else r"$X_\mathrm{L}=2\pi\,f\,L$"}[kind]
        ax.text(.01,.12,formula,color=INK,fontsize=12,va="center")
    else:
        ax.text(.01,.30,"Vergleiche Maxima und Nulldurchgänge.\nÄndere die Frequenz.",fontsize=10,color=GREY,va="center")
def timeplot(ax,p,m,kind,real):
    title(ax,"Spannung und Stromstärke")
    end=p["N"]/p["f"];t=p["t"];ts=np.linspace(0,t,max(2,int(850*t/end)+2));d=model(p,ts,kind,real)
    # Display on dual scales; both curves share the time axis and zero line.
    ax2=ax.twinx();um=max(p["U"],.1);im=max(m["ihat"]*1000,1.)
    ax.set(xlim=(0,end*1000),ylim=(-1.23*um,1.23*um),xlabel=r"$t$ / ms",ylabel=r"$U$ / V")
    # Give current and voltage visibly different plotted amplitudes. Both axes
    # remain centred on zero; physical values and phase are unchanged.
    ax2.set(ylim=(-1.85*im,1.85*im),ylabel=r"$I$ / mA")
    ax.yaxis.label.set_color(BLUE);ax2.yaxis.label.set_color(RED);ax.tick_params(axis="y",colors=BLUE);ax2.tick_params(axis="y",colors=RED)
    for a in (ax,ax2):
        a.spines["top"].set_visible(False);a.tick_params(labelsize=9);a.yaxis.set_major_locator(MaxNLocator(5))
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:num(x)))
    ax.xaxis.set_major_locator(MaxNLocator(8));ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:num(x)))
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8)
    a,=ax.plot(ts*1000,d["U"],c=BLUE,lw=2,label=r"$U(t)$")
    b,=ax2.plot(ts*1000,d["I"]*1000,c=RED,lw=2,ls="--",label=r"$I(t)$")
    ax.axvline(t*1000,color=GREY,ls=":",lw=1)
    ax.plot(t*1000,m["U"],"o",c=BLUE,ms=5);ax2.plot(t*1000,m["I"]*1000,"o",c=RED,ms=5)
    ax.legend(handles=[a,b],loc="upper right",fontsize=9,ncol=2,framealpha=.95)
    return ax2
def frequencyplot(ax,p,kind,real,show):
    title(ax,"Wechselstromwiderstände – Frequenzabhängigkeit")
    ff=np.geomspace(10,1000,400);curves=impedances(p,ff,real)
    labels=[r"$R$",r"$X_\mathrm{C}$",r"$Z_\mathrm{L}$" if real else r"$X_\mathrm{L}$"]
    for typ,curve,label,col in zip((R,C,L),curves,labels,(GREEN,ORANGE,PURPLE)):
        ax.plot(ff,curve,c=col,lw=2.5 if typ==kind else 1.25,alpha=1 if typ==kind else .6,label=label)
    vals=impedances(p,p["f"],real);k=(R,C,L).index(kind)
    ax.axvline(p["f"],color=GREY,ls=":",lw=1);ax.plot(p["f"],vals[k],"o",c=(GREEN,ORANGE,PURPLE)[k],ms=7)
    ax.set(xscale="log",yscale="log",xlim=(10,1000),xlabel=r"$f$ / Hz",ylabel="Widerstand / Ω")
    ax.set_xticks([10,20,50,100,200,500,1000]);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:num(x)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:num(x)))
    ax.grid(which="major",color="#dce3e8",lw=.7);ax.spines[["top","right"]].set_visible(False);ax.tick_params(labelsize=9)
    ax.legend(loc="best",fontsize=10,ncol=3,framealpha=.95)
    # Logarithmic scales are apparent from the tick spacing.
def draw(fig,p,kind=R,real=False,show=False):
    fig.clear();fig.set_facecolor("white");m=model(p,p["t"],kind,real)
    gs=fig.add_gridspec(1,2,left=.035,right=.94,top=.93,bottom=.085,wspace=.31,width_ratios=[.8,1.35])
    lg=gs[0].subgridspec(3,1,height_ratios=[.85,1.03,1.02],hspace=.30)
    circuit(fig.add_subplot(lg[0]),p,m,kind,real)
    phasors(fig.add_subplot(lg[1]),p,m)
    rows(fig.add_subplot(lg[2]),p,m,kind,real,show)
    rg=gs[1].subgridspec(2,1,hspace=.41);a=fig.add_subplot(rg[0]);a2=timeplot(a,p,m,kind,real)
    f=fig.add_subplot(rg[1]);frequencyplot(f,p,kind,real,show)
    fig.text(.035,.973,"Einzelne Bauteile an sinusförmiger Wechselspannung",fontsize=12,color=INK,fontweight="bold")
    fig.text(.035,.018,"Stationärer Wechselstrom; Zeigerlängen mit getrennten Maßstäben. Reale Spule: idealer Induktor mit Serienwiderstand.",fontsize=9,color=GREY)
    return a,a2,f

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from PIL import Image,ImageTk
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    root=tk.Tk();root.title("Physik · Wechselstromwiderstände");root.geometry("1450x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    header=ttk.Frame(root,padding=(14,6));header.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(header,text="Widerstand, Kondensator und Spule im Wechselstromkreis",font=("Arial",19,"bold")).pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    bg=ttk.Style().lookup("TFrame","background") or "#f0f0f0"
    # Tk may return a Windows system colour, e.g. SystemButtonFace.
    # Convert the theme colour to RGB for Matplotlib.
    bg_rgb=tuple(c/65535 for c in root.winfo_rgb(bg))
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=bg);sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));wid=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(wid,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.8),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();kind=tk.StringVar(value=R);real=tk.BooleanVar(value=False);show=tk.BooleanVar(value=False);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=();playing=False;last=0.;timer=None;updating=False;drag=False
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,kind.get(),real.get(),show.get());canvas.draw_idle()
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
    keep=[]
    def mathlabel(parent,tex):
        # Transparent raster matched to UI background, LaTeX-style subscript.
        f=Figure(figsize=(.33,.24),dpi=100);f.patch.set_facecolor(bg_rgb)
        f.text(.06,.45,tex,fontsize=11,va="center");a=FigureCanvasAgg(f);a.draw()
        pic=ImageTk.PhotoImage(Image.fromarray(np.asarray(a.buffer_rgba()).copy()));keep.append(pic)
        ttk.Label(parent,image=pic).pack(side="left")
    def control(k,label,unit,desc):
        if desc:ttk.Label(panel,text=desc).pack(anchor="w")
        frame=ttk.Frame(panel);frame.pack(fill="x",pady=(1,3));top=ttk.Frame(frame);top.pack(fill="x")
        if k=="RL":mathlabel(top,r"$R_\mathrm{L}$")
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
            change(k,v)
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
    def select():reset_time()
    def reset():
        stop();p.update(DEFAULT);kind.set(R);real.set(False);show.set(False);speed.set("1,0");sync(controls);schedule()
    section("Bauteil im Stromkreis")
    ttk.Combobox(panel,textvariable=kind,values=(R,C,L),state="readonly").pack(fill="x")
    kind.trace_add("write",lambda *a:select())
    ttk.Checkbutton(panel,text="Reale Spule mit Wicklungswiderstand",variable=real,command=select).pack(anchor="w",pady=3)
    section("Messung und Wiedergabe")
    buttons=ttk.Frame(panel);buttons.pack(fill="x")
    play=ttk.Button(buttons,text="Start",command=toggle);play.pack(side="left",fill="x",expand=True)
    ttk.Button(buttons,text="Anfang",command=reset_time).pack(side="left",fill="x",expand=True)
    control("t","t","ms","Zeit")
    ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w")
    ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    section("Darstellung")
    ttk.Checkbutton(panel,text="Formeln und Phasenwinkel anzeigen",variable=show,command=schedule).pack(anchor="w")
    section("Versuchsparameter")
    for k,label,unit,desc,*_ in PARAMS:control(k,label,unit,desc)
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=8)
    def locate(e):
        if not axes or e.xdata is None:return
        if e.inaxes in axes[:2]:set_time(e.xdata/1000)
        elif e.inaxes==axes[2]:change("f",e.xdata)
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in axes:stop();drag=True;locate(e)
    def motion(e):
        if drag and e.inaxes in axes[:2]:locate(e)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",motion);canvas.mpl_connect("button_release_event",release)
    root.protocol("WM_DELETE_WINDOW",lambda:(stop(),root.destroy()));refresh();root.mainloop()

class Tests(unittest.TestCase):
    def test_model(self):
        p=DEFAULT.copy();w=2*math.pi*p["f"]
        for k,real,phase in ((R,False,0),(C,False,-math.pi/2),(L,False,math.pi/2),(L,True,math.atan2(w*p["L"]*.001,p["RL"]))):
            m=model(p,np.linspace(0,1/p["f"],4001),k,real)
            self.assertAlmostEqual(m["phi"],phase)
            self.assertAlmostEqual(m["Z"]*m["ihat"],p["U"])
            self.assertAlmostEqual(np.mean(m["P"][:-1]),m["Pavg"])
            self.assertAlmostEqual(np.sqrt(np.mean(m["I"][:-1]**2)),m["Ieff"])
            self.assertAlmostEqual(m["Z"],impedances(p,p["f"],real)[(R,C,L).index(k)])
        a=impedances(p,50);b=impedances(p,100)
        self.assertAlmostEqual(a[0],b[0]);self.assertAlmostEqual(a[1],2*b[1]);self.assertAlmostEqual(2*a[2],b[2])
    def test_zero_and_real(self):
        p=DEFAULT.copy();p["U"]=0
        self.assertEqual(model(p,0,L,True)["I"],0)
        p["RL"]=0
        self.assertAlmostEqual(model(p,0,L,True)["Z"],model(p,0,L,False)["Z"])
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        f=Figure(figsize=(11,8),dpi=100);c=FigureCanvasAgg(f);p=DEFAULT.copy()
        for k,real in ((R,False),(C,False),(L,False),(L,True)):
            for t in (0,.013):
                p["t"]=t;draw(f,p,k,real,True);c.draw()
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

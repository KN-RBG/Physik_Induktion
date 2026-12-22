#!/usr/bin/env python3
"""Induktivität einer Spule – Physik Kursstufe 3.6.
Python 3, NumPy, Matplotlib, Tkinter. --test: Modelltests.
Ideale lange Spule, vollständig gefüllt mit linearem Kern.
"""
import math
import sys
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Arc, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator
INK="#253946"; BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"; GREY="#7a8791"
MU0=4*math.pi*1e-7
DEFAULT=dict(N=800.,A=4.,l=20.,mu=1.,I=.5,rate=100.)
SPECS=[
 ("N","n","",50.,2000.,10.,0,"Windungszahl"),
 ("A","A","cm²",1.,30.,.5,1,"Querschnittsfläche"),
 ("l","l","cm",5.,60.,.5,1,"Spulenlänge"),
 ("mu","μᵣ","",1.,1000.,1.,1,"Relative Permeabilität"),
 ("I","I","A",-2.,2.,.05,2,"Momentane Stromstärke"),
 ("rate","dI/dt","A/s",-500.,500.,5.,1,"Stromänderungsrate")]
INVESTIGATIONS={"Windungszahl n":"N","Querschnittsfläche A":"A","Spulenlänge l":"l","Relative Permeabilität μᵣ":"mu","Stromänderungsrate dI/dt":"rate"}
def f(v,n=2):
    if abs(v)<1e-12:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(v))))))
    s=f"{v:.{digits}f}".replace(".",",")
    return s.rstrip("0").rstrip(",")
def fmt(v,n):return f"{v:.{n}f}".replace(".",",")
def quantities(p):
    N=np.asarray(p["N"]);A=np.asarray(p["A"])*1e-4;l=np.asarray(p["l"])*1e-2;mu=np.asarray(p["mu"]);I=np.asarray(p["I"]);rate=np.asarray(p["rate"])
    L=MU0*mu*N*N*A/l;B=MU0*mu*N*I/l;phi=B*A;psi=N*phi;Uind=-L*rate
    return dict(L=L,B=B,phi=phi,psi=psi,Uind=Uind,aspect=l/(2*np.sqrt(A/math.pi)))
def response(p,key,value):
    q=quantities(dict(p,**{key:value}))
    return q["Uind"] if key=="rate" else q["L"]*1000
def xvalue(key,v,linearized):
    if linearized and key=="N":return np.asarray(v)**2
    if linearized and key=="l":return 100/np.asarray(v) # inverse meters
    return v
def axes_labels(key,linearized):
    if key=="N" and linearized:x=r"$n^2$"
    elif key=="l" and linearized:x=r"$1/l$ / m$^{-1}$"
    else:x={"N":r"$n$","A":r"$A$ / cm$^2$","l":r"$l$ / cm","mu":r"$\mu_r$","rate":r"$\mathrm{d}I/\mathrm{d}t$ / (A/s)"}[key]
    return x,r"$U_{\mathrm{ind}}$ / V" if key=="rate" else r"$L$ / mH"
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=9)
def line(ax,a,b,c=INK,lw=2,**kw):ax.plot([a[0],b[0]],[a[1],b[1]],color=c,lw=lw,solid_capstyle="round",**kw)
def arrow(ax,a,b,c=GREEN,lw=1.9):ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,lw=lw,color=c,zorder=7))
def coil(ax,p,r):
    ax.set(xlim=(0,12),ylim=(0,8.5),aspect="equal");ax.axis("off");title(ax,"Spule")
    # Schematic dimensions vary monotonically, but not to a common scale.
    cx=6;cy=4.4;w=3.1+5.8*(p["l"]-5)/55;h=1.2+2.05*(math.sqrt(p["A"])-1)/(math.sqrt(30)-1)
    x1=cx-w/2;x2=cx+w/2;rx=min(.29,w/15);ry=h/2
    if p["mu"]>1:
        ax.add_patch(Rectangle((x1,cy-ry*.86),x2-x1,1.72*ry,fc="#bdcbd3",ec="#6f8591",lw=1,alpha=.72,zorder=1))
        ax.text(cx,cy-ry-.58,r"Kern ($\mu_r$ = "+f(p["mu"])+")",color=GREY,ha="center",fontsize=10)
    else:ax.text(cx,cy-ry-.58,"Luftspule",color=GREY,ha="center",fontsize=10)
    # Visible windings are symbolic; count still represents relative turn density.
    count=int(round(7+20*(p["N"]-50)/1950))
    for x in np.linspace(x1,x2,count):
        ax.add_patch(Arc((x,cy),2*rx,2*ry,theta1=90,theta2=270,ec="#be8651",lw=1.1,ls="--",alpha=.7,zorder=2))
    for x in np.linspace(x1,x2,count):
        ax.add_patch(Arc((x,cy),2*rx,2*ry,theta1=-90,theta2=90,ec=ORANGE,lw=1.7,zorder=3))
    # leads and conventional direction, field arrows inside the coil
    line(ax,(x1,cy-ry),(x1-.8,cy-ry),ORANGE);line(ax,(x2,cy+ry),(x2+.8,cy+ry),ORANGE)
    if abs(p["I"])>1e-12:
        s=np.sign(p["I"])
        for yy in (cy-.32*ry,cy+.32*ry):
            a=cx-s*w*.27;b=cx+s*w*.27;arrow(ax,(a,yy),(b,yy),BLUE,2.1)
        ax.text(cx,cy+.65*ry,r"$\vec B$",color=BLUE,ha="center",fontsize=12,zorder=8)
        line(ax,(x1-.8,cy-ry),(x1-.8,cy-ry-.8),ORANGE)
        arrow(ax,(x1-.8,cy-ry-.40-.29*s),(x1-.8,cy-ry-.40+.29*s),GREEN)
        ax.text(x1-1.05,cy-ry-.42,r"$I$",color=GREEN,ha="right",va="center",fontsize=11)
    else:ax.text(cx,cy,r"$B=0$",color=BLUE,ha="center",va="center",fontsize=11,zorder=8)
    # length dimension outside winding envelope and area label well clear of it
    yy=cy+ry+.66
    line(ax,(x1,cy+ry+.12),(x1,yy+.17),GREY,.8);line(ax,(x2,cy+ry+.12),(x2,yy+.17),GREY,.8)
    ax.add_patch(FancyArrowPatch((x1,yy),(x2,yy),arrowstyle="<->",mutation_scale=10,color=GREY,lw=1.1))
    ax.text(cx,yy+.22,r"$l$ = "+f(p["l"])+" cm",ha="center",va="bottom",fontsize=11,color=INK)
    ax.text(.42,7.88,r"$n$ = "+f(p["N"]),color=INK,fontsize=11,ha="left")
    ax.text(11.57,7.88,r"$A$ = "+f(p["A"])+r" cm$^2$",color=INK,fontsize=11,ha="right")
    if float(r["aspect"])<4:ax.text(.42,.83,"Kurze Spule: Langspulennäherung nur eingeschränkt gültig.",color=RED,fontsize=8.5)
    ax.text(.42,.34,"Langspulenmodell – Windungen und Abmessungen schematisch.",color=GREY,fontsize=8.5)
def draw(fig,p,key,points=(),curve=False,linearized=False,formula=True):
    fig.clear();fig.set_facecolor("white");r=quantities(p)
    gs=fig.add_gridspec(1,2,left=.035,right=.975,bottom=.135,top=.93,width_ratios=[1,1.1],wspace=.22)
    lg=gs[0].subgridspec(2,1,height_ratios=[1.05,1],hspace=.15);coil(fig.add_subplot(lg[0]),p,r)
    info=fig.add_subplot(lg[1]);info.axis("off");title(info,"Berechnete Größen")
    rows=[(r"$L$",f(float(r["L"])*1e3)+" mH",PURPLE),(r"$B$",f(float(r["B"])*1000)+" mT",BLUE),
          (r"$\Phi$ (pro Windung)",f(float(r["phi"])*1e6)+" µWb",BLUE),
          (r"$\Psi=n\Phi$",f(float(r["psi"])*1000)+" mWb",BLUE),
          (r"$U_{\mathrm{ind}}$",f(float(r["Uind"]))+" V",RED)]
    for i,(label,val,c) in enumerate(rows):
        yy=.96-i*.112;info.text(.02,yy,label,va="center",fontsize=11,color=c);info.text(.98,yy,val,va="center",ha="right",fontsize=11,color=c);info.axhline(yy-.054,xmin=.02,xmax=.98,color="#e1e7eb",lw=.8)
    if formula:
        info.text(.02,.31,r"$L=\mu_0\mu_r\,\dfrac{n^2 A}{l}$",fontsize=15,color=PURPLE,va="center")
        info.text(.02,.14,r"$B=\mu_0\mu_r\,\dfrac{nI}{l},\quad U_{\mathrm{ind}}=-L\,\dfrac{\mathrm{d}I}{\mathrm{d}t}$",fontsize=12,color=INK,va="center")
    if p["mu"]>1:
        if abs(float(r["B"]))>1.:info.text(.02,.015,"Große Flussdichte: Kernsättigung nicht berücksichtigt.",fontsize=8,color=RED,va="bottom")
        else:info.text(.02,.015,"Linearer, vollständig gefüllter Kern; keine Sättigung.",fontsize=8,color=GREY,va="bottom")
    ax=fig.add_subplot(gs[1]);head="Selbstinduktionsspannung" if key=="rate" else "Abhängigkeit der Induktivität";title(ax,head)
    spec=next(s for s in SPECS if s[0]==key);lo,hi=spec[3:5]
    zz=np.linspace(lo,hi,600);xx=xvalue(key,zz,linearized);yy=response(p,key,zz)
    px=float(xvalue(key,p[key],linearized));py=float(response(p,key,p[key]))
    # Keep axes stable while scanning the selected parameter; include only
    # potential measurement range, not a pre-drawn curve in inquiry mode.
    ymin=min(0.,float(np.min(yy)));ymax=max(0.,float(np.max(yy)));dy=max(ymax-ymin,1e-9)
    xmin=min(float(np.min(xx)),0.) if key!="l" or linearized else float(np.min(xx));xmax=float(np.max(xx));dx=xmax-xmin
    ax.set(xlim=(xmin-.025*dx,xmax+.035*dx),ylim=(ymin-.055*dy,ymax+.10*dy),xlabel=axes_labels(key,linearized)[0],ylabel=axes_labels(key,linearized)[1])
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#adbcc5",lw=.8);ax.spines[["top","right"]].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(7))
    form=FuncFormatter(lambda v,pos:f(v));ax.xaxis.set_major_formatter(form);ax.yaxis.set_major_formatter(form)
    if curve:
        ix=np.argsort(xx);ax.plot(xx[ix],yy[ix],color=BLUE if key=="rate" else PURPLE,lw=2,label="Modellkurve")
    if points:
        a=np.array(points);ax.scatter(xvalue(key,a[:,0],linearized),a[:,1],s=35,facecolors=GREEN,edgecolors="white",linewidths=.6,label="Messpunkte",zorder=5)
    ax.plot(px,py,"o",color=ORANGE,ms=8,label="Aktueller Wert",zorder=7,mec="white",mew=.7)
    ax.legend(loc="best",fontsize=9)
    ax.text(.0,-.092,"Messpunkte: "+str(len(points))+"  ·  Übrige Parameter werden konstant gehalten.",transform=ax.transAxes,color=GREY,fontsize=9,va="top")
    return ax

def relevant_context(p,key):
    """Fixed parameters for one experimental series (I is not a factor of L)."""
    return tuple(p[k] for k in ("N","A","l","mu") if k!=key)
def add_point(points,p,key):
    x=float(p[key]);y=float(response(p,key,x))
    for i,(z,_) in enumerate(points):
        if abs(z-x)<1e-10:points[i]=(x,y);return
    points.append((x,y));points.sort()
def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Induktivität einer Spule");root.geometry("1420x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Induktivität einer Spule",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Abhängigkeit von Spulenabmessungen, Windungszahl und Kernmaterial").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=305,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();mode=tk.StringVar(value=next(iter(INVESTIGATIONS)));curve=tk.BooleanVar(value=False);lin=tk.BooleanVar(value=False);formula=tk.BooleanVar(value=True)
    controls={};pending=None;updating=False;points=[]
    def key():return INVESTIGATIONS[mode.get()]
    def refresh():
        nonlocal pending
        pending=None;draw(fig,p,key(),points,curve.get(),lin.get(),formula.get());canvas.draw_idle()
    def schedule():
        nonlocal pending
        if pending is None:pending=root.after(25,refresh)
    def sync(keys):
        nonlocal updating
        updating=True
        for k in keys:
            scale,sv,ent=controls[k];scale.set(p[k]);a=next(s for s in SPECS if s[0]==k);sv.set(fmt(p[k],a[6]))
        updating=False
    def update_table():
        for item in table.get_children():table.delete(item)
        k=key();spec=next(s for s in SPECS if s[0]==k);table.heading("x",text=spec[1]+(" / "+spec[2] if spec[2] else ""));table.heading("y",text="U_ind / V" if k=="rate" else "L / mH")
        for a,b in points:table.insert("","end",values=(f(a),f(b)))
    def clear(message=""):
        points.clear();update_table();status.set(message);schedule()
    def change(k,v,from_scale=False):
        if updating:return
        a=next(s for s in SPECS if s[0]==k);lo,hi,step=a[3:6]
        if from_scale:v=round(v/step)*step
        if k=="N":v=round(v)
        v=max(lo,min(hi,v));before=relevant_context(p,key())
        p[k]=v;sync((k,))
        if relevant_context(p,key())!=before and points:clear("Messreihe gelöscht: Konstante geändert.")
        else:schedule()
    def control(k):
        a=next(s for s in SPECS if s[0]==k);_,lab,unit,lo,hi,step,digits,desc=a
        ttk.Label(panel,text=desc).pack(anchor="w",pady=(2,0));frame=ttk.Frame(panel);frame.pack(fill="x",pady=2);top=ttk.Frame(frame);top.pack(fill="x")
        ttk.Label(top,text=lab,font=("Arial",10,"italic")).pack(side="left")
        if unit:ttk.Label(top,text=" / "+unit).pack(side="left")
        sv=tk.StringVar(value=fmt(p[k],digits));ent=ttk.Entry(top,textvariable=sv,width=8,justify="right");ent.pack(side="right")
        scale=ttk.Scale(frame,from_=lo,to=hi,orient="horizontal");scale.pack(fill="x",pady=(2,0));controls[k]=(scale,sv,ent);scale.set(p[k]);scale.configure(command=lambda val:change(k,float(val),True))
        def confirm(e=None):
            try:v=float(sv.get().strip().replace(",","."))
            except ValueError:v=float("nan")
            if not math.isfinite(v) or not lo-.0005<=v<=hi+.0005:sv.set(fmt(p[k],digits));return
            if abs(v-p[k])>1e-9:change(k,v)
        ent.bind("<Return>",confirm);ent.bind("<FocusOut>",confirm)
    def section(s):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    def choose():
        lin.set(False);linear_check.configure(state="normal" if key() in ("N","l") else "disabled")
        linear_check.configure(text="Linearisieren: n²" if key()=="N" else "Linearisieren: 1/l" if key()=="l" else "Linearisieren")
        clear()
    def take():
        add_point(points,p,key());update_table();status.set("");schedule()
    def reset():
        p.update(DEFAULT);mode.set(next(iter(INVESTIGATIONS)));curve.set(False);lin.set(False);formula.set(True);sync(controls);choose()
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w",pady=(3,3))
    box=ttk.Combobox(panel,textvariable=mode,values=tuple(INVESTIGATIONS),state="readonly");box.pack(fill="x");box.bind("<<ComboboxSelected>>",lambda e:choose())
    ttk.Checkbutton(panel,text="Modellkurve anzeigen",variable=curve,command=schedule).pack(anchor="w",pady=3)
    linear_check=ttk.Checkbutton(panel,text="Linearisieren: n²",variable=lin,command=schedule);linear_check.pack(anchor="w",pady=2)
    ttk.Checkbutton(panel,text="Modellformeln anzeigen",variable=formula,command=schedule).pack(anchor="w",pady=2)
    btns=ttk.Frame(panel);btns.pack(fill="x",pady=4);ttk.Button(btns,text="Messpunkt aufnehmen",command=take).pack(fill="x");ttk.Button(btns,text="Messreihe löschen",command=lambda:clear()).pack(fill="x",pady=(3,0))
    table=ttk.Treeview(panel,columns=("x","y"),show="headings",height=4);table.column("x",width=115,anchor="e");table.column("y",width=115,anchor="e");table.pack(fill="x",pady=3)
    status=tk.StringVar(value="");ttk.Label(panel,textvariable=status,foreground=GREY,wraplength=275).pack(anchor="w")
    section("Spule und Kern")
    for k in ("N","A","l","mu"):control(k)
    ttk.Label(panel,text="μᵣ = 1: Luftspule; μᵣ > 1: idealer linearer Kern.",foreground=GREY,wraplength=275).pack(anchor="w",pady=3)
    section("Strom")
    for k in ("I","rate"):control(k)
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=7)
    ttk.Label(panel,text="Bei Änderung einer konstant zu haltenden Spulengröße wird die Messreihe gelöscht. Die Modellkurve kann zur Kontrolle eingeblendet werden.",wraplength=275,foreground=GREY).pack(anchor="w",pady=4)
    sync(controls);choose();refresh();root.mainloop()

class ModelTests(unittest.TestCase):
    def test_formula(self):
        p=DEFAULT;q=quantities(p);self.assertAlmostEqual(q["L"],MU0*p["N"]**2*p["A"]*1e-4/(p["l"]*.01))
        self.assertAlmostEqual(q["psi"],q["L"]*p["I"])
    def test_dependencies(self):
        p=DEFAULT;L=quantities(p)["L"]
        for k,factor in [("N",4),("A",2),("l",.5),("mu",2)]:
            self.assertAlmostEqual(quantities(dict(p,**{k:2*p[k]}))["L"],L*factor)
        self.assertAlmostEqual(quantities(dict(p,I=-1,rate=-200))["L"],L)
    def test_induction(self):
        p=DEFAULT;q=quantities(p)
        self.assertAlmostEqual(q["Uind"],-q["L"]*p["rate"])
        self.assertEqual(quantities(dict(p,rate=0))["Uind"],0)
        self.assertEqual(quantities(dict(p,I=0))["B"],0)
        self.assertAlmostEqual(quantities(dict(p,rate=-p["rate"]))["Uind"],-q["Uind"])
    def test_linearized(self):
        p=DEFAULT;z=np.array([100.,200.,300.]);y=response(p,"N",z);np.testing.assert_allclose(y/xvalue("N",z,True),np.full(3,y[0]/z[0]**2))
        z=np.array([10.,20.,30.]);y=response(p,"l",z);np.testing.assert_allclose(y/xvalue("l",z,True),np.full(3,y[0]/10))
    def test_measurement(self):
        p=DEFAULT.copy();a=[];add_point(a,p,"N");add_point(a,p,"N");self.assertEqual(len(a),1)
        ctx=relevant_context(p,"N");p["N"]+=100;add_point(a,p,"N");self.assertEqual(len(a),2);self.assertEqual(ctx,relevant_context(p,"N"))
        p["I"]=0.;self.assertEqual(ctx,relevant_context(p,"N"));p["A"]+=1;self.assertNotEqual(ctx,relevant_context(p,"N"))
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,7.5));c=FigureCanvasAgg(fig)
        for k in INVESTIGATIONS.values():
            p=DEFAULT.copy();a=[];add_point(a,p,k);draw(fig,p,k,a,True,k in ("N","l"),True);c.draw()
        p=dict(DEFAULT,N=2000,A=30,l=5,mu=1000,I=-2)
        draw(fig,p,"mu",[],False,False,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

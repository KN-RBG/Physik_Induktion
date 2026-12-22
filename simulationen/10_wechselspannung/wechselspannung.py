#!/usr/bin/env python3
"""Erzeugung sinusförmiger Wechselspannung, Kursstufe 3.8.
Python 3, numpy, matplotlib, tkinter. --test führt Modell-/Renderingtests aus.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, Circle, Arc, Polygon
from matplotlib.ticker import FuncFormatter, MaxNLocator
BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; PURPLE="#805ca4"; ORANGE="#b97536"; INK="#253946"; GREY="#7a8791"
DEFAULT=dict(n=100.,B=.2,d=10.,w=8.,f=1.,cycles=2.,t=0.)
PARAMS=[
 ("n",r"$n$","","Windungszahl",1.,500.,1.,0),
 ("B",r"$B$","T","Magnetische Flussdichte",0.,1.,.01,2),
 ("d",r"$d$","cm","Länge der wirksamen Leiterstücke",1.,30.,.5,1),
 ("w",r"$2r$","cm","Schleifenbreite",1.,30.,.5,1),
 ("f",r"$f$","Hz","Drehfrequenz",.1,5.,.05,2),
 ("cycles",r"$N$","","Anzahl der Perioden",1.,4.,1.,0)]
def num(x,prec=2):
    if abs(x)<1e-12:return "0"
    digits=max(prec,min(9,2-int(math.floor(math.log10(abs(x))))))
    return f"{x:.{digits}f}".rstrip("0").rstrip(".").replace(".",",")
def fmt(x,d):return f"{x:.{d}f}".replace(".",",")
def model(p,t):
    t=np.asarray(t,dtype=float);w=2*math.pi*p["f"];a=w*t
    d=p["d"]*.01;r=p["w"]*.005;A=2*r*d;v=w*r
    phi=p["B"]*A*np.cos(a);Uhat=p["n"]*p["B"]*A*w
    return dict(alpha=a,omega=w,A=A,Ap=A*np.cos(a),phi=phi,Uhat=Uhat,U=Uhat*np.sin(a),v=v,vperp=v*np.sin(a),Umotion=2*p["n"]*p["B"]*d*v*np.sin(a),T=1/p["f"])
def arrow(ax,start,end,c=INK,lw=2,scale=12,**kw):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle="-|>",mutation_scale=scale,lw=lw,color=c,**kw))
def txt(ax,x,y,s,c=INK,**kw):ax.text(x,y,s,color=c,fontsize=10,**kw)
def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11,color=INK,pad=8)
def paxis(ax):
    ax.set_aspect("equal");ax.axis("off")
def rotor(ax,p,r,projection,velocity):
    title(ax,"Blick entlang der Drehachse")
    paxis(ax);ax.set(xlim=(-2.95,3.8),ylim=(-2.15,2.1))
    a=float(r["alpha"])%(2*math.pi);u=np.array([-math.sin(a),math.cos(a)]);n=np.array([math.cos(a),math.sin(a)])
    # Vec B along positive x, rotor cross-section of a rectangular loop.
    for y in np.linspace(-1.45,1.45,6):
        if p["B"]>0:arrow(ax,(-2.75,y),(3.55,y),BLUE,.8,10,alpha=.29,zorder=1)
    txt(ax,2.55,1.67,r"$\vec B$" if p["B"]>0 else r"$B=0$",BLUE,ha="center")
    rr=1.27;plus=rr*u;minus=-plus
    ax.add_patch(Circle((0,0),rr,fill=False,ls=":",lw=1,ec="#aebbc4"))
    ax.plot([minus[0],plus[0]],[minus[1],plus[1]],color=ORANGE,lw=4,solid_capstyle="round",zorder=4)
    for pos,label,c in [(plus,"1",RED),(minus,"2",BLUE)]:
        ax.add_patch(Circle(pos,.105,fc=c,ec="white",lw=.8,zorder=6))
        # Labels in rotor plane, not on arrows or moving endpoints.
        off=pos*.24;txt(ax,*(pos+off),label,c,ha="center",va="center",zorder=8)
    ax.add_patch(Circle((0,0),.052,fc=INK,zorder=8))
    # Area normal, length fixed; angle measured from positive B direction.
    arrow(ax,(0,0),1.03*n,PURPLE,2,12,zorder=7)
    txt(ax,*(1.15*n),r"$\vec A$",PURPLE,ha="center",va="center",zorder=8)
    if a>1e-6:
        aa=np.linspace(0,a,max(12,int(a*22)));ax.plot(.48*np.cos(aa),.48*np.sin(aa),color=PURPLE,lw=1.2,zorder=5)
        txt(ax,.68*math.cos(a/2),.68*math.sin(a/2),r"$\alpha$",PURPLE,ha="center",va="center",zorder=8)
    # Rotation arrow outside orbit, drawn mathematically positive.
    aa=np.linspace(1.02,1.68,25);ax.plot(1.72*np.cos(aa),1.72*np.sin(aa),color=INK,lw=1.1);arrow(ax,(1.72*math.cos(1.6),1.72*math.sin(1.6)),(1.72*math.cos(1.68),1.72*math.sin(1.68)),INK,1.2,9)
    txt(ax,-.56,1.82,r"$\omega$",INK,ha="center")
    if projection:
        # Positive signed perpendicular area for cos alpha > 0.
        xp=2.68;y0,y1=minus[1],plus[1]
        for pos in (minus,plus):ax.plot([pos[0],xp],[pos[1],pos[1]],ls="--",lw=.9,c=GREY,zorder=2)
        ax.plot([xp,xp],[min(y0,y1),max(y0,y1)],c=GREEN,lw=4,solid_capstyle="round",zorder=3)
        if abs(y0-y1)<1e-5:ax.plot(xp,0,"o",c=GREEN,ms=5)
        txt(ax,xp+.18,(y0+y1)/2,r"$A_\perp$",GREEN,va="center",ha="left")
        txt(ax,2.62,-1.84,r"$A_\perp=A\,\cos\,\alpha$",GREEN,ha="center")
    if velocity:
        for pos in (plus,minus):
            v=np.array([-pos[1],pos[0]])/rr*.65;end=pos+v;corner=pos+np.array([v[0],0])
            arrow(ax,pos,end,RED,1.7,10,zorder=8)
            if np.linalg.norm(v)>1e-8:
                ax.plot([pos[0],corner[0]],[pos[1],corner[1]],c=GREY,lw=1,ls="--",zorder=7)
                if abs(v[1])>1e-6:arrow(ax,corner,end,GREEN,1.3,9,zorder=8)
            txt(ax,*(end+.12*v/.65),r"$\vec v$",RED,ha="center",va="center",zorder=9)
        txt(ax,-2.74,-1.87,r"$v_\perp$: grüner Anteil",GREEN,ha="left")
def phasor(ax,p,r):
    title(ax,"Zeigerdiagramm")
    paxis(ax);ax.set(xlim=(-1.7,2.8),ylim=(-1.65,1.65))
    ax.add_patch(Circle((0,0),1,fill=False,ec="#b1c0c9",lw=1.2))
    ax.axhline(0,color="#b7c4cc",lw=.8);ax.axvline(0,color="#b7c4cc",lw=.8)
    a=float(r["alpha"])%(2*math.pi);X,Y=math.cos(a),math.sin(a);Uhat=r["Uhat"]
    if Uhat>0:
        arrow(ax,(0,0),(X,Y),PURPLE,2.4,14)
        ax.plot([X,1.72],[Y,Y],ls="--",color=GREY,lw=1.0)
        if abs(Y)>1e-8:arrow(ax,(1.72,0),(1.72,Y),BLUE,3,13)
        else:ax.plot(1.72,0,"o",color=BLUE,ms=5)
        txt(ax,.55*X-.12*Y,.55*Y+.12*X,r"$\hat U$",PURPLE,ha="center",va="center")
        aa=np.linspace(0,a,max(12,int(a*25)));ax.plot(.3*np.cos(aa),.3*np.sin(aa),color=PURPLE,lw=.9)
    else:ax.plot(0,0,"o",color=BLUE,ms=5)
    ax.plot([1.72,1.72],[-1.15,1.15],color=GREY,lw=.8)
    for val,lab in [(1,r"$+\hat U$"),(0,"0"),(-1,r"$-\hat U$")]:
        ax.plot([1.67,1.77],[val,val],color=GREY,lw=.8);txt(ax,1.83,val,lab,GREY,va="center")
    txt(ax,1.72,1.38,r"$U(t)$",BLUE,ha="center")
    txt(ax,-1.48,-1.42,r"$U=\hat U\,\sin\,\alpha$",BLUE)
def sketch(ax,p,r):
    # Oblique parallel projection of the rectangular rotor. Field along x;
    # depth axis is the rotation axis (z), not part of the cross-section.
    title(ax,"Räumliches Schaubild")
    paxis(ax);ax.set(xlim=(-2.7,2.7),ylim=(-1.7,1.7))
    a=float(r["alpha"]);u=np.array([-math.sin(a),math.cos(a),0.]);z=np.array([0.,0.,1.])
    def proj(q):return np.array([q[0]+.68*q[2],q[1]-.23*q[2]])
    for y in [-.95,-.35,.25,.85]:
        if p["B"]>0:arrow(ax,(-2.45,y),(2.45,y),BLUE,.9,10,alpha=.32)
    corners=[proj(s*u+v*z) for s,v in [(1,-1.15),(1,1.15),(-1,1.15),(-1,-1.15)]]
    ax.add_patch(Polygon(corners,closed=True,fc="#e4bd8e",alpha=.32,ec=ORANGE,lw=1.8,zorder=3))
    for k,c in [(0,RED),(2,BLUE)]:
        v1,v2=corners[k],corners[(k+1)%4]
        ax.plot([v1[0],v2[0]],[v1[1],v2[1]],color=c,lw=3,zorder=4)
    v1,v2=proj(-1.65*z),proj(1.65*z);ax.plot([v1[0],v2[0]],[v1[1],v2[1]],c=INK,ls="--",lw=1.3,zorder=5)
    n=proj(np.array([math.cos(a),math.sin(a),0.]))*.79;arrow(ax,(0,0),n,PURPLE,1.8,11,zorder=7)
    txt(ax,2.2,1.24,r"$\vec B$" if p["B"] else r"$B=0$",BLUE,ha="center")
    txt(ax,-2.55,-1.52,r"$A=2\,r\,d$; Drehachse gestrichelt",GREY,ha="left")
def plot_axes(ax,p,r,t,angle,flux,show_hat):
    end=p["cycles"]/p["f"];ts=np.linspace(0,t,max(2,int(1000*t/end)+2));data=model(p,ts)
    scale=2*math.pi*p["f"] if angle else 1;xx=ts*scale;pos=t*scale;maximum=end*scale
    title(ax,"Magnetischer Fluss pro Windung" if flux else "Induzierte Wechselspannung")
    key="phi" if flux else "U";color=GREEN if flux else BLUE;unit="mWb" if flux else "V";fac=1000 if flux else 1
    amp=(p["B"]*r["A"] if flux else r["Uhat"])*fac;yl=max(.001,amp*1.25)
    ax.set(xlim=(0,maximum),ylim=(-yl,yl),xlabel=r"$\alpha$ / rad" if angle else r"$t$ / s",ylabel=(r"$\Phi$" if flux else r"$U_{\mathrm{ind}}$")+" / "+unit)
    ax.grid(color="#dce3e8",lw=.7);ax.axhline(0,color="#aab8c2",lw=.9)
    ax.spines[["top","right"]].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(5));formatter=FuncFormatter(lambda v,i:num(v));ax.yaxis.set_major_formatter(formatter)
    if angle:
        steps=np.arange(0,maximum+1e-8,math.pi/2 if p["cycles"]<=2 else math.pi)
        labels=[]
        for x in steps:
            k=round(x/(math.pi/2))
            if k==0:labels.append("0")
            elif k==1:labels.append(r"$\pi/2$")
            elif k==2:labels.append(r"$\pi$")
            elif k%2==0:labels.append(r"$%d\pi$"%(k//2))
            else:labels.append(r"$%d\pi/2$"%k)
        ax.set_xticks(steps,labels)
    else:ax.xaxis.set_major_locator(MaxNLocator(8));ax.xaxis.set_major_formatter(formatter)
    if show_hat and amp>0:
        ax.axhline(amp,color=GREY,ls="--",lw=.9);ax.axhline(-amp,color=GREY,ls="--",lw=.9)
        ax.text(.99,.88,r"$\hat\Phi$" if flux else r"$\hat U$",transform=ax.transAxes,ha="right",color=GREY,fontsize=10)
    ax.plot(xx,data[key]*fac,c=color,lw=2);ax.plot(pos,float(r[key])*fac,"o",c=color,ms=6,zorder=6)
    ax.axvline(pos,color=PURPLE,ls=":",lw=1.2)
    ax.tick_params(labelsize=9)
def draw(fig,p,projection=True,velocity=False,flux=False,angle=False,show_hat=True):
    fig.clear();fig.set_facecolor("white");t=p["t"];r=model(p,t)
    g=fig.add_gridspec(2 if not flux else 3,3,left=.075,right=.975,bottom=.115,top=.89,wspace=.24,hspace=.65 if flux else .28,height_ratios=[1.05,1] if not flux else [1.32,.82,.82])
    fig.text(.075,.973,r"$\alpha$ = "+num(float(r["alpha"]))+" rad ("+num(math.degrees(float(r["alpha"])),1)+"°)    |    "+r"$\hat U$ = "+num(r["Uhat"])+" V    |    "+r"$U_{\mathrm{ind}}$ = "+num(float(r["U"]))+" V    |    "+r"$T$ = "+num(r["T"])+" s",fontsize=12,color=INK,va="center")
    fig.text(.075,.943,r"$A_\perp$ = "+num(float(r["Ap"])*1e4)+" cm²    |    "+r"$\Phi$ = "+num(float(r["phi"])*1000)+" mWb    |    "+r"$v_\perp$ = "+num(float(r["vperp"]))+" m/s",fontsize=10,color=GREY,va="center")
    fig.text(.5,.025,r"$U_{\mathrm{ind}}(t)=n\,B\,A\,\omega\,\sin(\omega\,t)=2\,n\,B\,d\,v\,\sin\,\alpha$"+"     |     "+r"$\omega=2\,\pi\,f,\quad \alpha=\omega\,t$",ha="center",fontsize=11,color=BLUE)
    rotor(fig.add_subplot(g[0,0]),p,r,projection,velocity)
    sketch(fig.add_subplot(g[0,1]),p,r)
    phasor(fig.add_subplot(g[0,2]),p,r)
    a=fig.add_subplot(g[1,:]);plot_axes(a,p,r,t,angle,False,show_hat)
    axes=[a]
    if flux:
        b=fig.add_subplot(g[2,:]);plot_axes(b,p,r,t,angle,True,show_hat);axes.append(b)
    return axes
def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Erzeugung sinusförmiger Wechselspannung");root.geometry("1450x900");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    header=ttk.Frame(root,padding=(14,6));header.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(header,text="Erzeugung sinusförmiger Wechselspannung",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(header,text="Rotierende Leiterschleife, Bewegungsinduktion und Zeigerdiagramm").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=310,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));wid=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(wid,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(11,7.8),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    p=DEFAULT.copy();project=tk.BooleanVar(value=True);vel=tk.BooleanVar(value=False);flux=tk.BooleanVar(value=False);angle=tk.BooleanVar(value=False);hat=tk.BooleanVar(value=True);speed=tk.StringVar(value="1,0")
    controls={};pending=None;axes=[];drag=False;playing=False;last=0.;timer=None;updating=False
    def refresh():
        nonlocal pending,axes
        pending=None;axes=draw(fig,p,project.get(),vel.get(),flux.get(),angle.get(),hat.get());canvas.draw_idle()
        r=model(p,p["t"]);a=float(r["alpha"]);values.set("α = "+num(a)+" rad = "+num(math.degrees(a),1)+"°\nT = "+num(r["T"])+" s   |   ω = "+num(r["omega"])+" rad/s\nA = "+num(r["A"]*1e4)+" cm²   |   A⊥ = "+num(float(r["Ap"])*1e4)+" cm²\nΦ = "+num(float(r["phi"])*1000)+" mWb\nv = "+num(r["v"])+" m/s   |   v⊥ = "+num(float(r["vperp"]))+" m/s\nÛ = "+num(r["Uhat"])+" V   |   Uᵢₙd = "+num(float(r["U"]))+" V")
        formula.set("Uᵢₙd = n B A ω sin α\n= 2 n B d v sin α\nα = ω t   |   ω = 2 π f")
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
        if from_scale or k in ("n","cycles"):v=round(v/d[6])*d[6]
        v=min(hi,max(lo,v))
        if v!=p[k]:p[k]=v;p["t"]=0.
        sync((k,"t"));schedule()
    def section(s):ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=s,font=("Arial",11,"bold")).pack(anchor="w",pady=(0,3))
    def control(k,label,unit,desc):
        if desc:ttk.Label(panel,text=desc).pack(anchor="w")
        frame=ttk.Frame(panel);frame.pack(fill="x",pady=(1,3));top=ttk.Frame(frame);top.pack(fill="x")
        # Use Unicode math symbols for Tk controls; plots use mathtext.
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
    def step(sign):
        stop();set_time(p["t"]+sign/(8*p["f"]))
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
    def reset():
        stop();p.update(DEFAULT);project.set(True);vel.set(False);flux.set(False);angle.set(False);hat.set(True);speed.set("1,0");sync(controls);schedule()
    section("Messung und Wiedergabe");buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=3)
    play=ttk.Button(buttons,text="Start",command=toggle);play.pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(buttons,text="Anfang",command=rewind).pack(side="left",expand=True,fill="x")
    stepbar=ttk.Frame(panel);stepbar.pack(fill="x",pady=2);ttk.Button(stepbar,text="−45°",command=lambda:step(-1)).pack(side="left",expand=True,fill="x",padx=(0,3));ttk.Button(stepbar,text="+45°",command=lambda:step(1)).pack(side="left",expand=True,fill="x")
    control("t","t","s","");ttk.Label(panel,text="Wiedergabegeschwindigkeit").pack(anchor="w");ttk.Combobox(panel,textvariable=speed,values=("0,1","0,25","0,5","1,0","2,0"),state="readonly").pack(fill="x")
    section("Darstellung")
    for s,var in [("Flächenprojektion",project),("Geschwindigkeitskomponenten",vel),("Diagramm des magnetischen Flusses",flux),("Winkel statt Zeit auf x-Achse",angle),("Scheitelwerte anzeigen",hat)]:ttk.Checkbutton(panel,text=s,variable=var,command=schedule).pack(anchor="w",pady=1)
    section("Versuchsparameter")
    for (k,_,unit,desc,lo,hi,st,d),lab in zip(PARAMS,("n","B","d","2r","f","N")):control(k,lab,unit,desc)
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=5)
    section("Momentanwerte")
    values=tk.StringVar();formula=tk.StringVar()
    ttk.Label(panel,textvariable=values,justify="left",font=("Arial",10)).pack(anchor="w",pady=3)
    ttk.Label(panel,textvariable=formula,justify="left",font=("Arial",11,"italic")).pack(anchor="w",pady=3)
    def seek(e):
        if e.inaxes not in axes or e.xdata is None:return
        stop();set_time(e.xdata/(2*math.pi*p["f"]) if angle.get() else e.xdata)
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
    def test_quarter_period(self):
        p=DEFAULT;T=1/p["f"];r=model(p,np.arange(5)*T/4)
        np.testing.assert_allclose(r["U"],r["Uhat"]*np.array([0,1,0,-1,0]),atol=1e-12)
        np.testing.assert_allclose(r["Ap"],r["A"]*np.array([1,0,-1,0,1]),atol=1e-12)
    def test_equivalent(self):
        p=DEFAULT;r=model(p,np.linspace(0,2,101));np.testing.assert_allclose(r["U"],r["Umotion"],atol=1e-12)
    def test_faraday(self):
        p=DEFAULT;t=np.linspace(.01,1.99,300);h=1e-6;u=-p["n"]*(model(p,t+h)["phi"]-model(p,t-h)["phi"])/(2*h)
        np.testing.assert_allclose(u,model(p,t)["U"],atol=1e-8)
    def test_frequency(self):
        p=DEFAULT;r=model(p,0);s=model(dict(p,f=2*p["f"]),0);self.assertAlmostEqual(s["Uhat"],2*r["Uhat"]);self.assertAlmostEqual(s["T"],r["T"]/2)
    def test_zero_field(self):
        r=model(dict(DEFAULT,B=0),.37);self.assertEqual(r["U"],0);self.assertEqual(r["phi"],0)
    def test_render(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(11,7.8));c=FigureCanvasAgg(fig)
        for t in (0,.125,.25,.5,.75):
            draw(fig,dict(DEFAULT,t=t),True,True,True,True,True);c.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import docs, hs, np, plt, save, curve
from matplotlib.patches import FancyArrowPatch
def geometry():
    f,a=plt.subplots(figsize=(hs.WIDTH,2.8))
    x=np.linspace(0,10,801)
    top=lambda u: .57*np.cos((u-2)*np.pi/3)
    bed=lambda u: -2.55+.68*np.exp(-((u-6.5)/2)**2)+.05*u
    a.fill_between(x,bed(x),top(x),color=hs.TEAL,alpha=.09)
    a.fill_between(x,-2.98,bed(x),color=hs.SAND)
    a.plot(x,top(x),color=hs.NAVY,lw=1.8)
    a.plot(x,bed(x),color=hs.OCHRE,lw=1.7)
    a.plot([0,10],[0,0],color=hs.SLATE,ls=(0,(4,4)),lw=.9)
    def arrow(p,q,style,col):
        a.add_patch(FancyArrowPatch(p,q,arrowstyle=style,mutation_scale=11,
                                   color=col,lw=1.1,shrinkA=0,shrinkB=0))
    arrow((0,-2.8),(0,1.1),'-|>',hs.INK)
    a.text(-.15,1.05,'$z$',ha='right',va='center')
    a.text(-.14,0,'0',ha='right',va='center')
    a.text(2, .8,'surface   $z=η(x,y,t)$',color=hs.NAVY,ha='center')
    a.text(8.9,.83,'$y$ fixed',ha='center',color=hs.SLATE)
    a.text(6.7,-2.55,'bed   $z=-d(x,y,t)$',color=hs.INK,ha='center')
    a.text(4.85,-1.2,'water',ha='center',color=hs.SLATE)
    for u,v,w,s,col in [(2,0,top(2),'$η$',hs.WINE),(2,bed(2),0,'$d$',hs.INK),
                       (8,bed(8),top(8),'$H=d+η$',hs.TEAL)]:
        arrow((u,v+.03),(u,w-.03),'<->',col)
        a.text(u+.16,(v+w)/2,s,color=col,va='center',fontsize=12)
    arrow((0,-3.19),(10,-3.19),'-|>',hs.INK)
    a.text(10.14,-3.19,'$x$',va='center')
    a.set(xlim=(-.42,10.4),ylim=(-3.35,1.22))
    a.axis('off')
    save(f,'geometry','Vertical section at fixed y. The surface elevation is measured up from zero and the depth down. Water fills the distance between the bed and the surface.')

def transfer():
    f,a=plt.subplots(figsize=(hs.WIDTH,1.95),layout='constrained')
    x=np.linspace(-np.pi,np.pi,241)
    for i,y,l in [(0,np.cos(x),'Initially'),(1,np.sin(x),'Sent'),(2,-np.sin(x),'Reversed sign')]:
        curve(a,i,x,y,l,30)
    a.set(xticks=np.arange(-2,3)*np.pi/2,xticklabels=['$-π$','$-π/2$','0','$π/2$','$π$'],
          ylabel='Elevation / amplitude',ylim=(-1.15,1.15),yticks=[-1,0,1],xlabel='Position  $kx$')
    a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=3)
    save(f,'transfer','After one quarter period the right gauge records a crest with the sent phase and a trough with the opposite sign.')

def speeds():
    data=np.loadtxt(docs/'data/speeds.csv',delimiter=',',skiprows=2)
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.78),layout='constrained')
    for i,B in enumerate(np.unique(data[:,0])):
        _,x,_,c,v=data[data[:,0]==B].T
        j=(x>=.03)&(x<=100)
        if i==1:
            for k,q,l in [(0,c,'Crest'),(1,v,'Packet')]:
                curve(a,k,x[j],q[j],l,58)
                m=q.argmin()
                a.scatter(x[m],q[m],color=[hs.NAVY,hs.WINE][k],s=23,zorder=5)
        curve(b,i,x[j],v[j]/c[j],['0','0.01','1/3','16'][i],53)
    for ax in (a,b):
        ax.set(xscale='log',xlabel='Relative depth  $kd$',xlim=(.03,100),xticks=[.1,1,10,100],
               xticklabels=['0.1','1','10','100'])
        ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=9)
    a.set(ylabel='Speed / $\\sqrt{gd}$',ylim=(.18,1.57))
    b.set(ylabel='Packet / crest speed',ylim=(.4,2),yticks=[.5,1,1.5,2])
    save(f,'speeds','Crest and packet speeds at B equal to 0.01, with their minima marked. The ratio on the right rises above three halves for B equal to 16.')

def errors():
    data=np.loadtxt(docs/'data/errors.csv',dtype=str,delimiter=',',skiprows=2)
    f,axes=plt.subplots(1,2,figsize=(hs.WIDTH,2.5),layout='constrained')
    for ax,T in zip(axes,['Float32','Float64']):
        x,*y=data[data[:,0]==T,1:].astype(float).T
        groups=np.array_split(np.arange(len(x)),22)
        for i,(values,label) in enumerate(zip(y,['Frequency','Phase speed','Group speed'])):
            curve(ax,i,[x[g].mean() for g in groups],[values[g].max() for g in groups],label,3)
        ax.set(xlabel='Binary exponent of $k$',title=T,ylim=(0,1.9e-7 if T=='Float32' else 4e-16))
        ax.ticklabel_format(axis='y',scilimits=(0,0),useMathText=True)
    axes[0].set_ylabel('Peak relative error')
    f.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=3)
    save(f,'accuracy','Peak relative errors of the library against a 256-bit calculation over 22 consecutive bands of wavenumbers for each precision.')

def packet():
    f,axes=plt.subplots(2,1,figsize=(hs.WIDTH,2.55),layout='constrained',sharex=True)
    x=np.linspace(-40,105,2500)
    for a,t in zip(axes,[0,16*np.pi]):
        p=1/32
        u=(1+p)*x-np.sqrt(1+p)*t
        v=(1-p)*x-np.sqrt(1-p)*t
        y=(np.cos(u)+np.cos(v))/2
        env=np.abs(np.cos((u-v)/2))
        a.plot(x,y,color=hs.NAVY,lw=.9)
        a.plot(x,env,color=hs.WINE,lw=1.2,ls='--')
        a.plot(x,-env,color=hs.WINE,lw=1.2,ls='--')
        a.set(xlim=(-36,78),yticks=[-1,0,1],ylabel='$t=0$' if t==0 else '$t=16π$')
        a.axvline(t*(np.sqrt(1+p)+np.sqrt(1-p))/2,color=hs.TEAL,ls=':',lw=1.5)
    axes[1].set_xlabel('Horizontal position  $x$')
    save(f,'beats','Two neighbouring gravity waves in deep water. The dotted carrier phase moves about twice as far as the centre of the dashed envelope.')
def limits():
    data=np.loadtxt(docs/'data/regimes.csv',delimiter=',',skiprows=2)
    x,y=data[:,0],100*data[:,1:]
    f,a=plt.subplots(figsize=(hs.WIDTH,3.1),layout='constrained')
    names=['Shallow water equations','Korteweg and de Vries','Serre, Green and Naghdi','Improved Serre, Green and Naghdi','Deep water']
    for i,label in enumerate(names):
        curve(a,i,x,y[:,i],label,(9*i,48))
    for level in (-2.5,2.5):
        a.axhline(level,color=hs.SLATE,ls=':',lw=1)
    for border in (np.pi/10,np.pi):
        a.axvline(border,color=hs.SLATE,lw=.8)
    for place,word in [(.178,'shallow'),(1,'intermediate'),(5.4,'deep')]:
        a.text(place,1.045,word,ha='center',va='center',color=hs.SLATE,transform=a.get_xaxis_transform())
    a.set(xscale='log',xlim=(.11,9),ylim=(-30,30),xlabel='Relative depth  $kd$',ylabel='Error of the speed in per cent',
          xticks=[.2,.5,1,2,5],xticklabels=['0.2','0.5','1','2','5'],yticks=range(-30,31,10))
    a.minorticks_off()
    f.legend(loc='outside upper center',ncol=3,fontsize=9)
    save(f,'limits','Relative error of the speed of a small wave against the relative depth. The shallow water equations exceed 5 per cent error beyond relative depth 0.54, Korteweg and de Vries beyond 1.07, while Serre exceeds 2.5 per cent beyond 1.56, improved Serre beyond 2.75 and deep water below 1.98.')

def crests():
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.7),layout='constrained')
    data=np.loadtxt(docs/'data/crests.csv',delimiter=',',skiprows=2)
    for i,(j,label) in enumerate([(4,'The full equations'),(1,'Korteweg and de Vries'),(2,'Serre, Green, Naghdi'),(3,'Improved Serre, Green, Naghdi')]):
        curve(a,i,data[:,j],data[:,0],label,(45+15*i,60))
    a.set(xlim=(0,5),ylim=(0,.54),xlabel='Distance from the crest  $x/d$',ylabel='Elevation  $η/d$')
    data=np.loadtxt(docs/'data/front.csv',delimiter=',',skiprows=2)
    for i,label in enumerate(['At the start','Halfway','At the end']):
        curve(b,i+3 if i else 0,data[:,i+1],data[:,0],label,(100+40*i,150))
    b.set(xlim=(-22,30),ylim=(0,.34),xlabel='Distance from the observer  $x/d$',ylabel='Elevation  $η/d$')
    for ax in (a,b):
        ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=1,fontsize=9)
    save(f,'crests','Left panel, one side of four crests half as high as the water is deep. Around the exact wave of the full equations the one of Korteweg and de Vries is narrower, that of Serre, Green and Naghdi the widest and that of the improved equations in between. Right panel, a long crest in the shallow water equations. Its front leans forward and becomes vertical while its back flattens.')

def checkpointing():
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.85),layout='constrained')
    # Left panel: exact space-time reversal diagram for CheckpointingPlan(10, 3).
    rows=[]
    with open(docs/'data/checkpointing_schedule.csv') as fh:
        for line in list(fh)[2:]:
            idx,kind,st,tg,sl=line.strip().split(',')
            rows.append((kind,int(st),int(tg),int(sl)))
    sweep=1
    stores=[]
    for kind,st,tg,sl in rows:
        if kind=='store':
            stores.append((st,sweep,sl))
        elif kind=='advance':
            a.annotate('',xy=(tg,sweep),xytext=(st,sweep),
                       arrowprops=dict(arrowstyle='-|>',color=hs.NAVY,lw=1.25,shrinkA=1,shrinkB=1))
        elif kind=='reverse':
            a.plot([st,tg],[sweep,sweep],color=hs.WINE,lw=2.4,solid_capstyle='butt',zorder=4)
            a.scatter([st],[sweep],color='white',edgecolor=hs.WINE,s=24,zorder=5,linewidths=1.2)
            sweep+=1
    # Recompute exact lifelines per store instance so vertical guides stop at each slot's final restore.
    active={}
    segments=[]
    sweep=1
    for kind,st,tg,sl in rows:
        if kind=='store':
            if sl in active:
                segments.append(active[sl])
            active[sl]=[st,sweep,sweep]
        elif kind=='restore':
            if sl in active:
                active[sl][2]=sweep
        elif kind=='reverse':
            sweep+=1
    for seg in active.values():
        segments.append(seg)
    for x0,y0,y1 in segments:
        if y1>y0:
            a.plot([x0,x0],[y0,y1],color=hs.SLATE,ls=':',lw=1.0,zorder=1)
    for st,sw,sl in stores:
        a.scatter([st],[sw],marker='s',color='white',edgecolor=hs.OCHRE,s=34,zorder=6,linewidths=1.3)
    # Clean proxy legend above left panel.
    a.plot([],[],color=hs.NAVY,lw=1.35,label='Advance')
    a.plot([],[],color=hs.WINE,lw=2.4,label='Reverse')
    a.scatter([],[],marker='s',color='white',edgecolor=hs.OCHRE,s=30,linewidths=1.3,label='Checkpoint')
    a.set(xlim=(-0.6,10.5),ylim=(10.7,0.3),xticks=range(0,11,2),yticks=[1,3,5,7,10],
          xlabel='Time step  $k$',ylabel='Reverse sweep  $j$')
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=3,fontsize=8.5,handlelength=1.4,columnspacing=0.9)

    # Right panel: recomputation factor p(m, s)/m vs trajectory length m.
    data=np.loadtxt(docs/'data/checkpointing.csv',delimiter=',',skiprows=2)
    snaps_vals=[2,4,8,16,32]
    for i,s in enumerate(snaps_vals):
        sub=data[data[:,0]==s]
        curve(b,i,sub[:,1],sub[:,5],f'$s={s}$',(i,5))
    b.set(xscale='log',yscale='log',xlim=(8,1.35e6),ylim=(0.8,4e3),
          xticks=[10,1e2,1e3,1e4,1e5,1e6],
          xlabel='Time steps  $m$',ylabel='Recomputation ratio  $p(m,s)/m$')
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=3,fontsize=8.5,handlelength=1.4,columnspacing=0.9)
    save(f,'checkpointing','Left panel, optimal binomial checkpointing schedule for ten steps and three snapshots, showing forward advances, six stored checkpoints and ten reverse steps. Right panel, minimal recomputation ratio p(m, s)/m against the number of time steps m from ten to one million for two to thirty-two snapshots.')

def precision():
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.9),layout='constrained')
    # Left panel: Higham conditioning forward-error bound B(T, kappa) vs condition number kappa.
    rows={'Float16':[],'Float32':[],'Float64':[],'Double64':[]}
    with open(docs/'data/precision_bounds.csv') as fh:
        for line in list(fh)[2:]:
            t,k,v=line.strip().split(',')
            if t in rows:
                rows[t].append((float(k),float(v)))
    for i,(label,pts) in enumerate([('Float16',rows['Float16']),('Float32',rows['Float32']),
                                    ('Float64',rows['Float64']),('Double64',rows['Double64'])]):
        arr=np.array(pts)
        mask=(arr[:,1]>=1e-33)&(arr[:,1]<=10.0)
        curve(a,i,arr[mask,0],arr[mask,1],label,(i,10))
    a.axhline(1e-4,color=hs.SLATE,ls='--',lw=1.0)
    a.axhline(1e-5,color=hs.SLATE,ls=':',lw=0.9)
    a.text(5e16,5e-4,r'$\tau=10^{-4}$',color=hs.SLATE,fontsize=8.5,ha='center')
    a.text(5e16,4e-7,r'$10^{-5}$',color=hs.SLATE,fontsize=8.0,ha='center')
    a.set(xscale='log',yscale='log',xlim=(1,1e20),ylim=(1e-32,1e0),
          xticks=[1,1e4,1e8,1e12,1e16,1e20],
          yticks=[1e-30,1e-24,1e-18,1e-12,1e-6,1e0],
          xlabel=r'Condition number  $\kappa$',ylabel=r'Forward error bound  $B(T,\kappa)$')
    a.minorticks_off()
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.02),ncol=2,fontsize=8.5,handlelength=1.5,columnspacing=1.0)

    # Right panel: measured Fourier modal energies of an analytic wave in Float32 vs Float64.
    spec=np.loadtxt(docs/'data/precision_spectrum.csv',delimiter=',',skiprows=2)
    k,ex,e32,e64=spec[:,0],spec[:,1],spec[:,2],spec[:,3]
    a_tail=b.axvspan(42,63,color=hs.SAND,alpha=0.85,zorder=0)
    curve(b,0,k,ex,'Exact',8)
    curve(b,1,k,e32,'Float32',(2,8))
    curve(b,2,k,e64,'Float64',(5,8))
    b.text(52.5,2e-4,'tail band',color=hs.SLATE,fontsize=8.5,ha='center')
    b.set(yscale='log',xlim=(1,63),ylim=(1e-36,1e1),
          xticks=[1,16,32,42,63],
          yticks=[1e-32,1e-24,1e-16,1e-8,1e0],
          xlabel=r'Wavenumber mode  $k$',ylabel=r'Modal energy  $|c_k|^2$')
    b.minorticks_off()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.02),ncol=3,fontsize=8.5,handlelength=1.5,columnspacing=0.9)
    save(f,'precision','Left panel, Higham normwise forward-error bound against matrix condition number for Float16, Float32, Float64 and 106-bit Double64, with dashed escalation threshold tau equal to 10 to the minus 4. Right panel, Fourier modal energies of a periodic analytic wave on 128 points with exact phase reduction in Float32 and Float64 compared with exact exponential decay, showing the Float32 floor below 4e-15 from mode 24, the Float64 floor near 1e-34 to 3e-32 from mode 56 and the shaded upper-third spectral tail band.')

def tut_shoaling():
    data=np.loadtxt(docs/'data/tut_shoaling.csv',delimiter=',',skiprows=2)
    d,kd,c,cg,lam,err_sh,err_dp=data.T
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.75),layout='constrained')
    curve(a,0,d,c,'Crest speed $c$',20)
    curve(a,1,d,cg,'Packet speed $c_g$',20)
    a.plot(d,np.sqrt(9.80665*d),color=hs.SLATE,ls='--',lw=1.1,label=r'Shallow $\sqrt{gd}$')
    a.axhline(9.3665,color=hs.WINE,ls=':',lw=0.95)
    for dm in (200.0,40.0,15.0,2.0):
        a.axvline(dm,color=hs.SAND,lw=0.9,zorder=0)
    a.set(xscale='log',xlim=(250,1),ylim=(0,22),xlabel='Water depth  $d$ (m)',
          ylabel='Speed (m/s)',xticks=[200,40,15,2],xticklabels=['200','40','15','2'])
    a.minorticks_off()
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.5)

    curve(b,0,d,err_sh,'Shallow approx.',20)
    curve(b,2,d,err_dp,'Deep approx.',20)
    b.axhline(0,color=hs.SLATE,lw=0.8)
    b.axhspan(-5,5,color=hs.SAND,alpha=0.7,zorder=0)
    b.set(xscale='log',xlim=(250,1),ylim=(-25,110),xlabel='Water depth  $d$ (m)',
          ylabel='Wavelength error (%)',xticks=[200,40,15,2],xticklabels=['200','40','15','2'])
    b.minorticks_off()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.5)
    save(f,'tut_shoaling','Left panel, crest speed, packet speed and shallow-water speed of a 12-second swell shoaling from 250 m to 1 m depth, showing the 20 per cent group-speed rise near 40 m. Right panel, relative wavelength error of shallow-water and deep-water approximations across the same depths.')

def tut_regime():
    spec_kd,spec_v,spec_e=[],[],[]
    bars=[]
    with open(docs/'data/tut_regime.csv') as fh:
        for line in list(fh)[2:]:
            sec,col1,col2,col3=line.strip().split(',')
            if sec=='spectrum':
                spec_kd.append(float(col1)); spec_v.append(float(col2)); spec_e.append(float(col3))
            else:
                bars.append((col1,float(col2),float(col3)))
    kd,v,e=np.array(spec_kd),np.array(spec_v),np.array(spec_e)
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.85),layout='constrained')
    a.plot(kd,100*v,color=hs.NAVY,lw=1.4)
    a.fill_between(kd,0,100*v,where=(e<=0.025),color=hs.TEAL,alpha=0.28,label=r'$|e| \leqslant 2.5\%$')
    a.fill_between(kd,0,100*v,where=(e>0.025)&(e<=0.10),color=hs.OCHRE,alpha=0.35,label='2.5% to 10%')
    a.fill_between(kd,0,100*v,where=(e>0.10),color=hs.WINE,alpha=0.38,label='> 10% (refused)')
    a.axvline(1.0506,color=hs.INK,ls='--',lw=1.0)
    a.text(1.45,6.2,r'peak $k_p d=1.05$',fontsize=8.2,color=hs.INK)
    a.set(xscale='log',xlim=(0.45,14),ylim=(0,7.2),xlabel='Relative depth  $kd$',
          ylabel='Modal variance share (%)',xticks=[0.5,1,2,5,10],xticklabels=['0.5','1','2','5','10'])
    a.minorticks_off()
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.0,columnspacing=0.8)

    labels_map={'hydrostatic':'Shallow','kdv':'KdV','bbm':'BBM (custom)',
                'serre':'Serre','improved_serre':'Improved SGN','deep':'Deep'}
    y=np.arange(len(bars))
    w_vals=[r[1] for r in bars]
    s_vals=[r[2] for r in bars]
    h=0.36
    b.barh(y+h/2,w_vals,height=h,color=hs.OCHRE,alpha=0.75,label='> 2.5% (warn)')
    b.barh(y-h/2,s_vals,height=h,color=hs.WINE,alpha=0.85,label='> 10% (stop)')
    b.axvline(10.0,color=hs.INK,ls='--',lw=1.0)
    b.set(yticks=y,yticklabels=[labels_map[r[0]] for r in bars],xlim=(0,105),
          xlabel='Affected sea variance (%)')
    b.invert_yaxis()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.0,columnspacing=0.8)
    save(f,'tut_regime','Left panel, 80-mode 7-second Pierson-Moskowitz variance spectrum in 10 m depth shaded by Serre speed error up to kd equal to 13.1, showing the peak inside the safe band while 11.7 per cent of variance lies in the refused tail. Right panel, warning and refusal variance shares across five built-in models and custom BBM against the 10 per cent refusal threshold.')

def tut_solver():
    vc,pa=[],[]
    with open(docs/'data/tut_solver.csv') as fh:
        for line in list(fh)[2:]:
            sec,x,y1,y2=line.strip().split(',')
            if sec=='vcurve':
                vc.append((float(x),float(y1),float(y2)))
            else:
                pa.append((float(x),float(y1),float(y2)))
    vc=np.array(vc); pa=np.array(pa)
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.75),layout='constrained')
    curve(a,0,vc[:,0],vc[:,1],'Exact real adjoint',4)
    curve(a,1,vc[:,0],vc[:,2],'Holomorphic bug',4)
    ref_x=np.array([1e-5,1e-1])
    a.plot(ref_x,0.03*ref_x**2,color=hs.SLATE,ls=':',lw=1.0,label=r'$O(\varepsilon^2)$ slope')
    a.set(xscale='log',yscale='log',xlim=(1e-12,1e-1),ylim=(1e-12,5),
          xticks=[1e-12,1e-9,1e-6,1e-3,1e-1],
          xlabel=r'Step size  $\varepsilon$',ylabel='Relative gradient error')
    a.minorticks_off()
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.0)

    curve(b,2,pa[:,0],pa[:,1],r'$m = 10\,000$',2)
    b.axvline(14,color=hs.WINE,ls='--',lw=1.0)
    b.text(15.5,24,r'$s = \lceil\log_2 m\rceil = 14$'+'\n(4.61×)',fontsize=8.2,color=hs.WINE)
    b.set(xscale='log',yscale='log',xlim=(1.8,72),ylim=(2.5,130),
          xticks=[2,4,8,14,32,64],xticklabels=['2','4','8','14','32','64'],
          xlabel='Checkpoint slots  $s$',ylabel=r'Recomputation  $p(m,s)/m$')
    b.minorticks_off()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=1,fontsize=8.5)
    save(f,'tut_solver','Left panel, finite-difference verification V-curve for the 64-step 4-slot checkpointed adjoint of a complex envelope solver, separating the exact real-paired adjoint from a broken holomorphic Jacobian. Right panel, recomputation factor against checkpoint slots for 10,000 steps, marking the logarithmic knee at 14 snapshots.')

def tut_precision():
    sm,cd=[],[]
    with open(docs/'data/tut_precision.csv') as fh:
        for line in list(fh)[2:]:
            sec,x,y1,y2,y3=line.strip().split(',')
            if sec=='sum':
                sm.append((float(x),float(y1),float(y2),float(y3)))
            else:
                cd.append((float(x),float(y1),float(y2),float(y3)))
    sm=np.array(sm); cd=np.array(cd)
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.8),layout='constrained')
    curve(a,1,sm[:,0],sm[:,1],'Float32 sum',1)
    curve(a,0,sm[:,0],sm[:,2],'Float64 acc.',1)
    a.plot(sm[:,0],sm[:,3],color=hs.SLATE,ls=':',lw=1.0,label=r'$N u(\mathrm{Float32})$')
    a.axhline(1e-4,color=hs.OCHRE,ls='--',lw=1.0)
    a.text(2.5e2,1.6e-4,'warn $10^{-4}$',fontsize=8.0,color=hs.OCHRE)
    a.set(xscale='log',yscale='log',xlim=(80,1.3e6),ylim=(1e-17,1e-1),
          xticks=[1e2,1e3,1e4,1e5,1e6],yticks=[1e-16,1e-12,1e-8,1e-4,1e-1],
          xlabel='Grid points  $N$',ylabel='Relative energy sum error')
    a.minorticks_off()
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.0)

    m32=cd[:,1]>0
    mb32=cd[:,3]>0
    curve(b,1,cd[m32,0],cd[m32,1],'Float32 solve',3)
    curve(b,0,cd[:,0],cd[:,2],'Float64 solve',5)
    b.plot(cd[mb32,0],cd[mb32,3],color=hs.WINE,ls='--',lw=1.0,label='Float32 bound')
    b.axhline(1e-4,color=hs.SLATE,ls=':',lw=1.0)
    b.axvline(838.8,color=hs.WINE,ls=':',lw=0.9)
    b.axvline(4.50e11,color=hs.NAVY,ls=':',lw=0.9)
    b.set(xscale='log',yscale='log',xlim=(10,1e14),ylim=(1e-17,1e1),
          xticks=[1e2,1e5,1e8,1e11,1e14],yticks=[1e-16,1e-12,1e-8,1e-4,1e0],
          xlabel=r'Condition number  $\kappa$',ylabel='Relative forward error')
    b.minorticks_off()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,fontsize=8.0)
    save(f,'tut_precision','Left panel, relative error of summing Float32 wave energies over up to one million grid points in Float32 versus a widened Float64 accumulator. Right panel, measured forward error of an ill-conditioned 2 by 2 linear solve in Float32 and Float64 compared against the Higham bound and the escalation cliffs at condition numbers 839 and 4.5e11.')

def breaking():
    data = np.loadtxt(docs/'data/breaking.csv', delimiter=',', skiprows=2)
    c, index, threshold, age, limit, rate = data.T
    fig, (left, right) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.65),
                                     layout='constrained')
    left.axhspan(0.85, 0.86, color=hs.SAND, zorder=0)
    curve(left, 0, c, index, 'Crest index', [20, 40])
    curve(left, 1, c, threshold, 'Limit', [])
    left.set(xlabel='Crest speed  $c$', ylabel='Flux ratio  $B_x$',
             xlim=(0.79, 1.11), ylim=(0.69, 1.04), xticks=[0.8, 0.9, 1, 1.1],
             yticks=[0.7, 0.8, 0.855, 0.95, 1])
    curve(right, 0, age, rate, 'Rise rate', [0, 25, 50])
    curve(right, 1, age, limit, 'Limit', [0, 25, 50])
    right.set(xlabel=r'Front age  $a\sqrt{g/H}$', ylabel=r'Rate / $\sqrt{gH}$',
              xlim=(-0.25, 6.25), ylim=(0.08, 0.72), xticks=[0, 2.5, 5, 6],
              yticks=[0.15, 0.4, 0.65])
    for ax in (left, right):
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1), ncol=2,
                  fontsize=9, columnspacing=0.9)
    collisions = hs.check_overlaps(fig)
    if collisions:
        raise ValueError(collisions)
    save(fig, 'breaking', 'At water speed 0.8, slowing the crest from 1 to 0.9 '
         'raises the index through 0.855. A rise rate of 0.4 meets the falling '
         'limit at scaled age 2.5 and remains above it thereafter.')
    # The SVG writer leaves indentation on otherwise empty lines.
    svg = docs/'figures/breaking.svg'
    svg.write_text(''.join(line for line in svg.read_text().splitlines(keepends=True)
                           if line.strip()))

geometry()
breaking()
transfer()
crests()
limits()
speeds()
errors()
packet()
checkpointing()
precision()
tut_shoaling()
tut_regime()
tut_solver()
tut_precision()

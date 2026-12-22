(function(){
  'use strict';
  // Сетка коронки и двух корней. Сглаживание поверхности по Кэтмуллу — Кларку.
  const PI = Math.PI, TAU = PI * 2;
  const { sin, cos, exp, sqrt, pow, abs, min, max } = Math;
  const clamp = (v, a, b) => max(a, min(v, b));
  const bell = x => exp(-x*x);
  const blend = (a,b,t) => a*(1-t)+b*t;
  const sum3 = (a,b) => [a[0]+b[0],a[1]+b[1],a[2]+b[2]];
  const scale3 = (p,f) => [p[0]*f,p[1]*f,p[2]*f];

  function refine(mesh){
    const {points:P, faces:F} = mesh;
    const V=P.length, newF=[], edges=new Map();
    const acc=P.map(()=>[0,0,0]), counts=new Uint8Array(V);
    const out=new Array(V);
    for(const face of F){
      const center=scale3(sum3(sum3(P[face[0]],P[face[1]]),sum3(P[face[2]],P[face[3]])),0.25);
      const c=out.push(center)-1, mid=[];
      for(let k=0;k<4;k++){
        const a=face[k], b=face[(k+1)%4], key=min(a,b)*V+max(a,b);
        if(!edges.has(key)) edges.set(key, out.push(scale3(sum3(P[a],P[b]),0.25))-1);
        const idx=edges.get(key);
        out[idx]=sum3(out[idx],scale3(center,0.25));
        mid.push(idx);
        acc[a]=sum3(acc[a],sum3(P[b],center));
        counts[a]++;
      }
      for(let k=0;k<4;k++) newF.push([face[k],mid[k],c,mid[(k+3)%4]]);
    }
    for(let i=0;i<V;i++){
      const n=counts[i];
      out[i]=sum3(scale3(P[i],1-2/n),scale3(acc[i],1/(n*n)));
    }
    return {points:out, faces:newF};
  }

  function tooth(crown){
    const points=[], faces=[];
    const make=p=>points.push(p)-1;
    const nx=12,nz=10;
    function perimeter(w){
      const list=[];
      for(let j=0;j<nz;j++) list.push([0,j]);
      for(let i=0;i<w;i++) list.push([i,nz]);
      for(let j=nz;j>0;j--) list.push([w,j]);
      for(let i=w;i>0;i--) list.push([i,0]);
      return list;
    }
    function join(a,b){
      for(let i=0;i<a.length;i++){
        const j=(i+1)%a.length;
        faces.push([a[i],b[i],b[j],a[j]]);
      }
    }
    function cap(prev,w,y){
      const center=make([0,y,0]);
      const p=points[center];
      for(const id of prev){
        p[0]+=points[id][0]/prev.length;
        p[2]+=points[id][2]/prev.length;
      }
      const inner=prev.map(id=>{
        const q=points[id];
        return make([blend(p[0],q[0],.44),y,blend(p[2],q[2],.44)]);
      });
      join(prev,inner);
      for(let i=0;i<inner.length;i+=2) faces.push([inner[i],center,inner[(i+2)%inner.length],inner[i+1]]);
    }
    // Слегка асимметричные бугры, продольная борозда и боковые фиссуры.
    function top(u,v){
      const cusp=(x,z,h)=>h*bell((u-x)/.485)*bell((v-z)/.50);
      const hill=cusp(-.57,.54,.255)+cusp(.50,.58,.30)+cusp(-.54,-.52,.31)+cusp(.54,-.55,.247);
      const groove=.097*bell((u-.092*sin(v*4)-.04*v)/.13)*(.72+.28*cos(v*4))
                  +.109*bell((v+.08*sin(u*5)+.045)/.14)*(.77+.23*cos(u*4));
      return 1.016+hill-groove-.138*(u**8+v**8)+.06*u**8*v**8+.012*sin(6*u-2*v);
    }
    function crownPoint(u,v,rx,rz,h,lobe){
      const r=u*u*v*v;
      let x=rx*u*(1-.105*r-.072*v*v);
      let z=rz*v*(1-.125*r-.064*u*u);
      x+=lobe*(.022*cos(v*5.3)*u+.018*sin(u*3+v));
      z+=lobe*(.025*sin(5*u+.2)-.086*v*bell((u-.1*v)/.15)-.035*cos(6*u)*v);
      return [x-.025*h,h,z+.024*u];
    }
    const grid=[];
    for(let i=0;i<=nx;i++){
      grid[i]=[];
      for(let j=0;j<=nz;j++){
        const u=i*2/nx-1,v=j*2/nz-1;
        grid[i][j]=make(crownPoint(u,v,.925,.74,top(u,v),1));
        if(i&&j) faces.push([grid[i-1][j-1],grid[i-1][j],grid[i][j],grid[i][j-1]]);
      }
    }
    const rim=perimeter(nx);
    let ring=rim.map(([i,j])=>grid[i][j]);
    function layer(y,rx,rz,lobe,follow=0,indent=0){
      const next=rim.map(([i,j])=>{
        const u=i*2/nx-1, v=j*2/nz-1;
        const h=y+(top(u,v)-.92)*follow;
        const p=crownPoint(u,v,rx,rz,h,lobe);
        p[2]-=indent*v*bell(u/.32);
        return make(p);
      });
      join(ring,next);
      ring=next;
    }
    layer(.815,1.017,.831,.91,.91);
    layer(.625,1.082,.863,.76,.65);
    layer(.428,1.063,.832,.52,.32);
    if(crown){
      layer(.260,.986,.768,.35,.22);
      layer(.129,.871,.70,.22,.16);
      layer(.085,.832,.65,.18,.10);
      layer(.073,.756,.606,.13,.04);
      cap(ring,nx,.088);
      for(const p of points){ p[0]*=.86; p[1]=.81*p[1]+.47; p[2]*=.86; }
    }else{
      layer(.218,.98,.742,.36,.20,.016);
      layer(.020,.906,.669,.28,.03,.055);
      layer(-.13,.886,.602,.19,.05,.146);
      const belt=new Map(rim.map(([i,j],k)=>[i*100+j,ring[k]]));
      for(let j=1;j<nz;j++){
        const v=j*2/nz-1;
        belt.set(nx/2*100+j,make([-.018+.013*v,-.233+.079*v*v,.423*v]));
      }
      const half=perimeter(nx/2);
      for(const side of [-1,1]){
        let root=half.map(([i,j])=>belt.get((i+(side>0?nx/2:0))*100+j));
        const right=side===1;
        // Ось, толщина и кривизна каждого корня от шейки до верхушки.
        for(const [y,cx,rx,rz,dz] of [
          [-.269,.46,.403,.557,.005],[-.396,.508,.330,.501,.012],
          [-.632,.540,.294,.429,.009],[-.888,.555,.261,.353,-.014],
          [-1.117,.596,.219,.277,-.045],[-1.282,.646,.158,.196,-.088],
          [-1.384,.664,.098,.119,-.134],[-1.428,.66,.052,.067,-.156]
        ]){
          const t=clamp((-y-.24)/1.15,0,1);
          const lower=half.map(([i,j])=>{
            const u=i*4/nx-1, v=j*2/nz-1;
            const a=u*sqrt(1-(.44+.06*t)*v*v), b=v*sqrt(1-(.42+.08*t)*u*u);
            const x=side*cx+rx*a+(right?.019:-.037)*sin(t*PI)+.049*t;
            const z=dz*(right?.45:1.2)+b*rz+.029*u-.027*b*bell((u+.22*side)/.22)*(1-t);
            return make([x,y+(right?.085:-.056)*t,z]);
          });
          join(root,lower);
          root=lower;
        }
        cap(root,nx/2,right?-1.363:-1.501);
      }
    }
    const sculpt=refine(refine({points,faces}));
    for(const p of sculpt.points){
      const u=p[0]/(crown?.86:1), v=p[2]/(crown?.68:.79);
      const h=crown?(p[1]-.47)/.81:p[1];
      const k=clamp((h-.74)/.22,0,1);
      const line=(v+.06*sin(u*7.)-.026*sin(u*17.));
      const cross=u-.053*sin(v*8.)-.044*v;
      const delta=(.077*bell(line/.091)*bell(u/.53)+.049*bell(cross/.12)*bell(v/.74))-
          .048*bell((abs(u)-.39)/.25)*bell((abs(v)-.39)/.30);
      p[1]-=delta*k;
    }
    return sculpt;
  }


  // Профиль тела импланта и спиральная резьба.
  function turned(profile,segments=112,thread=false){
    const points=[],faces=[];
    for(let j=0;j<profile.length;j++){
      const [y,r]=profile[j];
      for(let i=0;i<segments;i++){
        const a=TAU*i/segments;
        let radius=r;
        if(thread){
          const f=clamp((-y-.485)/.14,0,1)*clamp((1.46+y)/.14,0,1);
          const phase=(-y-.45)/.112+a/TAU;
          const h=phase-Math.floor(phase);
          const cut=pow(max(0,cos(3*a-2.8*y)),24)*clamp((-y-.9)/.29,0,1);
          const peak=clamp(min(h/.33,(1-h)/.9),0,.68);
          radius+=f*(.12*peak*(1-.91*cut)-.040*cut);
        }
        points.push([radius*cos(a),y,radius*sin(a)]);
        if(j){
          const b=j*segments+i, c=j*segments+(i+1)%segments;
          faces.push([b-segments,c-segments,c,b]);
        }
      }
    }
    return {points,faces};
  }
  function abutment(){
    return turned([[.303,.001],[.303,.202],[.29,.227],[.044,.276],
      [.007,.315],[-.022,.366],[-.037,.376],[-.055,.374],[-.074,.359],[-.113,.294],
      [-.143,.264],[-.155,.208],[-.225,.204],[-.236,.186],[-.239,.001]]);
  }
  function implant(){
    const profile=[[-.345,.001],[-.345,.17],[-.316,.229],[-.313,.284],
      [-.319,.32],[-.333,.336],[-.36,.337],[-.37,.332],
      [-.382,.318],[-.389,.335],[-.412,.335],[-.426,.313],
      [-.437,.333],[-.455,.331],[-.47,.308],[-.485,.322]];
    for(let i=0;i<=184;i++){
      const t=i/184;
      profile.push([-.50-.957*t,.318-.036*t-.072*t**4]);
    }
    profile.push([-1.486,.197],[-1.512,.167],[-1.526,.12],[-1.53,.001]);
    return turned(profile,104,true);
  }
  function sphere(){
    const rows=[];
    for(let i=0;i<=32;i++){
      const a=.002+(PI-.004)*i/32;
      rows.push([cos(a),sin(a)]);
    }
    return turned(rows,48);
  }
  function compileMesh(gl,geometry){
    const {points,faces}=geometry;
    const attrs=new Float32Array(points.length*6);
    const idx=new Uint16Array(faces.length*6);
    points.forEach((p,i)=>attrs.set(p,i*6));
    let k=0;
    for(const [a,b,c,d] of faces){
      idx[k++]=a; idx[k++]=b; idx[k++]=c;
      idx[k++]=c; idx[k++]=d; idx[k++]=a;
      const A=points[a], B=points[b], C=points[c], D=points[d];
      const x=C[0]-A[0], y=C[1]-A[1], z=C[2]-A[2];
      const u=D[0]-B[0], v=D[1]-B[1], w=D[2]-B[2];
      const nx=y*w-z*v, ny=z*u-x*w, nz=x*v-y*u;
      for(const i of [a,b,c,d]){
        attrs[i*6+3]+=nx; attrs[i*6+4]+=ny; attrs[i*6+5]+=nz;
      }
    }
    const vb=gl.createBuffer(), ib=gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER,vb);
    gl.bufferData(gl.ARRAY_BUFFER,attrs,gl.STATIC_DRAW);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ib);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,idx,gl.STATIC_DRAW);
    return {vb,ib,len:k};
  }


  function makeRenderer(canvas){
    const gl=canvas.getContext('webgl',{alpha:true, antialias:true, preserveDrawingBuffer:false, depth:true, stencil:false});
    if(!gl) return null;
    const program=gl.createProgram();
    function addShader(type,src){
      const shader=gl.createShader(type);
      gl.shaderSource(shader,src);
      gl.compileShader(shader);
      if(!gl.getShaderParameter(shader,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
      gl.attachShader(program,shader);
      gl.deleteShader(shader);
    }
    addShader(gl.VERTEX_SHADER,`  attribute vec3 aPos, aNormal;
  uniform vec3 uAngles, uOffset;
  uniform vec2 uScale;
  uniform float uSize, uLift;
  varying vec3 vNormal,vPoint,vLocal;

  vec3 turn(vec3 p){
    vec3 c=cos(uAngles), s=sin(uAngles);
    p.xz=mat2(c.y,-s.y,s.y,c.y)*p.xz;
    p.yz=mat2(c.x,s.x,-s.x,c.x)*p.yz;
    p.xy=mat2(c.z,s.z,-s.z,c.z)*p.xy;
    return p;
  }
  void main(){
    vLocal=aPos;
    vPoint=turn((aPos+vec3(0.,uLift,0.))*uSize)+uOffset;
    vNormal=turn(normalize(aNormal));
    gl_Position=vec4(vPoint.xy*uScale,-vPoint.z*.18,1.-vPoint.z*.089);
  }
`);
    addShader(gl.FRAGMENT_SHADER,`  precision highp float;
  varying vec3 vNormal,vPoint,vLocal;
  uniform int uMaterial;
  uniform float uOpacity;

  float sq(float x){return x*x;}
  float sat(float x){return clamp(x,0.,1.);}
  float beam(vec3 r, vec3 l, float power){return pow(sat(dot(r,normalize(l))),power);}
  float panel(vec3 r, vec3 l, vec2 spread, float blur){
    vec3 w=normalize(l), x=normalize(cross(vec3(0.,1.,0.),w)), y=cross(w,x);
    vec2 q=abs(vec2(dot(r,x),dot(r,y)))/spread;
    float d=pow(q.x,4.)+pow(q.y,4.);
    return (1.-smoothstep(1.-blur,1.+blur,d))*step(0.,dot(r,w));
  }
  vec3 porcelain(vec3 n,vec3 r,vec3 V){
    vec3 p=vLocal;
    float nv=sat(dot(n,V));
    float rim=1.-nv;
    float key=sat(.51+.52*dot(n,normalize(vec3(-.68,.92,.67))));
    float side=sat(dot(n,normalize(vec3(.95,.38,-.2))));
    float neck=1.-smoothstep(-.38,.25,p.y);
    float ao=1.;
    if(uMaterial==0){
      ao-=.38*exp(-sq(p.x/.36)-sq((p.y+.38)/.78))*neck;
      ao-=.10*sat(-sign(p.x)*n.x)*neck;
      ao-=.14*exp(-sq(p.x/.43)-sq(p.z/.35))*smoothstep(.52,.84,p.y);
      ao-=.06*exp(-sq((p.x-.03)/.18))*smoothstep(.25,.9,p.y);
    }else{
      ao-=.23*exp(-sq(p.x/.33)-sq(p.z/.33))*sat(-n.y);
    }
    vec3 base=mix(vec3(.21,.36,.62),vec3(.934,.951,.98),pow(key,.765));
    base+=vec3(-.027,-.018,-.004)*n.y;
    base+=vec3(.037,.046,.042)*beam(n,vec3(-.40,.23,.92),4.);
    base+=vec3(.028,.013,-.01)*key*key;
    base-=vec3(.060,.045,.006)*neck;
    base+=vec3(.018,.102,.19)*pow(side,1.55);
    base+=vec3(.055,.156,.24)*sat(-n.y)*(.40+.6*rim);
    base*=ao;
    float edge=pow(rim,2.45);
    base=mix(base,vec3(.49,.87,1.),edge*.75);
    base+=vec3(.30,.32,.22)*pow(rim,5.);
    vec3 light=vec3(-.92,.55,.54);
    float left=beam(r,light,12.);
    float band=panel(r,light,vec2(.148,.452),.98);
    float strip=panel(r,vec3(-1.,.36,-.27),vec2(.049,.56),.99);
    float back=panel(r,vec3(.96,.23,-.84),vec2(.089,.72),1.);
    float top=panel(r,vec3(.36,1.,.04),vec2(.58,.07),.99);
    base+=vec3(1.,1.,1.)*(left*.059+band*.15+strip*.18+top*.075);
    base+=vec3(.78,.92,1.)*(back*.203+beam(r,vec3(.96,.23,-.86),6.)*.113);
    base+=vec3(.028,.087,.16)*beam(r,vec3(.91,-.30,.0),4.);
    base+=vec3(.075,.1,.115)*panel(r,vec3(.9,.52,.11),vec2(.07,.33),.94);
    base+=vec3(.17,.41,.53)*beam(r,vec3(.15,-1.,-.77),8.)*.45;
    return base;
  }
  vec3 metal(vec3 n,vec3 r,vec3 V){
    float stripe=.5+.5*sin(2.3+atan(r.x,r.z)*3.+r.y*.42);
    float k=.26+.17*r.y+.33*stripe;
    k+=.326*pow(stripe,5.)-.10*pow(1.-stripe,6.);
    k+=.17*smoothstep(.84,.99,cos(atan(r.x,r.z)*5.-.2));
    k+=.35*panel(r,vec3(-.83,.1,.27),vec2(.29,.98),.54);
    k+=.45*panel(r,vec3(.92,.2,-.3),vec2(.19,.90),.95);
    k-=.16*exp(-sq((r.y+.12)*6.));
    vec3 color=mix(vec3(.052,.136,.245),vec3(.93,.977,1.),k);
    color+=vec3(.09,.36,.51)*pow(sat(1.-dot(n,V)),2.);
    color+=vec3(.20,.28,.34)*pow(abs(r.y),6.);
    return color;
  }
  vec4 water(vec3 n,vec3 r,vec3 V){
    float f=sat(1.-dot(n,V));
    float fres=smoothstep(.24,.98,f);
    float glint=beam(r,vec3(-.66,.80,.41),64.)+.36*beam(r,vec3(-.64,.73,.43),17.);
    glint+=.87*beam(r,vec3(-.33,.74,.68),95.);
    float caustic=pow(sat(dot(n,normalize(vec3(.56,-.82,.47)))),14.);
    float shine=glint+caustic*.94+.82*pow(f,6.);
    vec3 col=mix(vec3(.038,.50,.84),vec3(.53,.98,1.),fres);
    col+=vec3(.38,.63,.68)*caustic+vec3(.32,.52,.59)*glint;
    col+= .12*n.y;
    col=mix(col,vec3(1.),sat(shine*.86));
    return vec4(col,sat(.14+fres*.66+shine+.22*sat(n.y)));
  }
  void main(){
    vec3 n=normalize(vNormal), V=normalize(vec3(0.,0.,11.236)-vPoint);
    vec3 r=reflect(-V,n);
    vec4 col;
    if(uMaterial==3) col=water(n,r,V);
    else if(uMaterial==2) col=vec4(metal(n,r,V),1.);
    else col=vec4(porcelain(n,r,V),1.);
    gl_FragColor=vec4(col.rgb,col.a*uOpacity);
  }
`);
    gl.bindAttribLocation(program,0,'aPos');
    gl.bindAttribLocation(program,1,'aNormal');
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const uniform=name=>gl.getUniformLocation(program,'u'+name);
    const angles=uniform('Angles'), offset=uniform('Offset'), scale=uniform('Scale');
    const size=uniform('Size'), lift=uniform('Lift'), mat=uniform('Material'),opacity=uniform('Opacity');
    const models={};
    function loadModel(id){
      if(models[id]) return;
      if(id===0) models[0]=[compileMesh(gl,tooth(false))];
      else models[1]=[compileMesh(gl,tooth(true)),compileMesh(gl,abutment()),compileMesh(gl,implant())];
    }
    const bubble=compileMesh(gl,sphere());
    gl.enableVertexAttribArray(0);
    gl.enableVertexAttribArray(1);
    gl.enable(gl.DEPTH_TEST);
    gl.enable(gl.CULL_FACE);
    gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    function draw(mesh,material,dy=0,alpha=1){
      gl.uniform1f(lift,dy);
      gl.uniform1f(opacity,alpha);
      gl.uniform1i(mat,material);
      gl.bindBuffer(gl.ARRAY_BUFFER,mesh.vb);
      gl.vertexAttribPointer(0,3,gl.FLOAT,false,24,0);
      gl.vertexAttribPointer(1,3,gl.FLOAT,false,24,12);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,mesh.ib);
      gl.drawElements(gl.TRIANGLES,mesh.len,gl.UNSIGNED_SHORT,0);
    }
    const drops=[
      [-1.42,.96,-.26,.187,.98],[-1.24,1.31,-1.,.039,.50],
      [1.52,1.3,-.75,.053,.83],[1.705,.40,-.55,.142,.91],
      [1.36,-.799,.86,.212,.96],[1.78,-.52,.6,.048,.56],
      [-1.69,-.43,.37,.071,.9],[-1.37,-1.02,.75,.099,.91],
      [-1.73,-1.07,-1.21,.033,.8],[1.125,-1.32,-1.,.042,.75]
    ];
    function render({model=0,pitch=.335,yaw=-.32,roll=-.258,y=0,x=0,t=0,zoom=1,open=1,water=true}={}){
      loadModel(model);
      const w=canvas.width,h=canvas.height;
      gl.viewport(0,0,w,h);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      const s=min(w/4.25,h/3.65);
      gl.uniform2f(scale,2*s/w,2*s/h);
      gl.uniform3f(angles,pitch,yaw,roll);
      gl.uniform3f(offset,x,y+.00,0);
      gl.uniform1f(size,zoom);
      const parts=models[model];
      if(model===1){
        draw(parts[0],1,(open-1)*.344);
        draw(parts[1],2,(open-1)*.12);
        draw(parts[2],2,(1-open)*.172);
      } else draw(parts[0],0);
      if(water){
        gl.enable(gl.BLEND);
        gl.uniform3f(angles,0,0,0);
        drops.forEach(([dx,dy,z,r,a],i)=>{
          const u=t*(.5+.035*i)+3*i;
          gl.uniform1f(size,r);
          gl.uniform3f(offset,dx+.044*cos(u),dy+.058*sin(u),z);
          draw(bubble,3,0,a);
        });
        gl.disable(gl.BLEND);
      }
    }
    return render;
  }


  const viewer=document.querySelector('.viewer');
  const hero=document.querySelector('.hero');
  const quickLinks=document.querySelector('.float-cta');
  if('IntersectionObserver' in window && quickLinks){
    // В начале страницы уже есть кнопки записи и звонка.
    const syncLinks=show=>{
      quickLinks.setAttribute('aria-hidden',String(!show));
      quickLinks.toggleAttribute('inert',!show);
    };
    syncLinks(hero.getBoundingClientRect().bottom<128);
    new IntersectionObserver(([entry])=>syncLinks(!entry.isIntersecting),
      {rootMargin:'-128px 0px 0px 0px'}).observe(hero);
  }
  if(!viewer) return;
  const art=viewer.querySelector('.viewer-art');
  const canvas=art.querySelector('canvas'), poster=art.querySelector('img');
  const switcher=viewer.querySelector('.model-switch'), choices=switcher.querySelectorAll('button');
  const spin=viewer.querySelector('.spin');
  const images=[poster.getAttribute('src'),'assets/implant.webp'];
  const names=['зуба','импланта'];
  const poses=[
    {pitch:.393,yaw:-.267,roll:-.228,zoom:1.014},
    {pitch:.049,yaw:-.35,roll:-.205,zoom:1.012}
  ];
  const reduced=matchMedia('(prefers-reduced-motion: reduce)');
  let render, model=0, angle=0, tilt=0, target=0, tiltTarget=0;
  let hover=0, rise=0, viewX=0, viewY=0;
  let frame=0, visible=true, last=0, intro=0, swap=1;
  let turn=null, drag=null;
  switcher.hidden=false;
  function reset(){
    drag=null; turn=null;
    angle=target=tilt=tiltTarget=viewX=viewY=hover=rise=0;
    art.classList.remove('dragging');
  }
  function describe(){
    const deg=(Math.round(angle*180/PI)%360+360)%360;
    if(art.getAttribute('aria-valuenow')===String(deg) && art.getAttribute('aria-label')==='Поворот модели '+names[model] && spin.title.includes(reduced.matches?'45°':'360°')) return;
    art.setAttribute('aria-label','Поворот модели '+names[model]);
    art.setAttribute('aria-valuenow',String(deg));
    art.setAttribute('aria-valuetext',deg+'°');
    spin.setAttribute('aria-label',reduced.matches?'Повернуть модель на 45°':'Повернуть модель на 360°');
    spin.title=spin.getAttribute('aria-label');
  }
  for(const choice of choices){
    choice.addEventListener('click',()=>{
      const id=Number(choice.dataset.choice);
      if(id===model){
        reset(); intro=5; swap=1; update();
        return;
      }
      model=id;
      viewer.dataset.model=String(id);
      for(const el of choices) el.setAttribute('aria-pressed',String(el===choice));
      poster.src=images[id];
      poster.alt='Объёмная модель '+names[id];
      reset();
      intro=5; swap=reduced.matches?1:0;
      if(render) describe();
      update();
    });
  }
  // Рендерим только при изменениях в зоне видимости. В покое кадр сохраняется.
  function update(){
    if(!frame && render && visible && !document.hidden) frame=requestAnimationFrame(tick);
  }
  function suspend(){
    cancelAnimationFrame(frame);
    frame=last=0;
    update();
  }
  function resize(){
    const w=art.getBoundingClientRect().width;
    if(!w) return;
    const width=Math.min(1488,Math.round(w*clamp(window.devicePixelRatio||1,1.55,2.5)));
    if(width!==canvas.width){
      canvas.width=width;
      canvas.height=Math.round(width*365/425);
    }
    update();
  }
  const smooth=t=>t*t*(3-2*t);
  function tick(now){
    frame=0;
    const dt=last?min(.1,(now-last)/1000):.016;
    last=now;
    const quiet=reduced.matches;
    if(quiet){intro=5; swap=1; hover=rise=0; turn=null;}
    intro=min(5,intro+dt);
    swap=min(1,swap+dt/.78);
    if(turn){
      turn.progress=min(1,turn.progress+dt/2.45);
      angle=target=turn.start+TAU*smooth(turn.progress);
      if(turn.progress===1){angle=target=turn.start; turn=null;}
    }
    const damp=quiet||drag?1:1-exp(-dt*14);
    const follow=(v,goal,k)=>abs(v-goal)<.0006?goal:blend(v,goal,k);
    angle=follow(angle,target,damp);
    tilt=follow(tilt,tiltTarget,damp);
    viewX=follow(viewX,hover,quiet?1:1-exp(-dt*7));
    viewY=follow(viewY,rise,quiet?1:1-exp(-dt*7));
    const base=poses[model], phase=intro*TAU/5;
    const bob=sin(phase)*.039, ease=smooth(swap);
    try{
      render({
        model,
        pitch:base.pitch+tilt+viewY+bob*.51,
        yaw:base.yaw+angle+viewX+sin(phase)*.113+(1-ease)*.62,
        roll:base.roll+.012*sin(phase),
        y:.022+bob, t:intro,
        zoom:base.zoom*(.902+.098*ease),open:ease
      });
    }catch(e){
      fallback();return;
    }
    if(!art.classList.contains('live')){
      art.classList.add('live');
      art.setAttribute('tabindex','0');
      art.setAttribute('role','slider');
      art.setAttribute('aria-describedby','viewer-help');
      art.setAttribute('aria-valuemin','0');
      art.setAttribute('aria-valuemax','359');
      art.setAttribute('title','Потяните, чтобы повернуть. Нажмите для поворота на 30°');
      describe();
      spin.hidden=false;
    }
    if(drag || document.activeElement===art) describe();
    if(swap<1||intro<5||turn||angle!==target||tilt!==tiltTarget||viewX!==hover||viewY!==rise) update();
    else {last=0; describe();}
  }
  function manual(){
    turn=null;intro=5;swap=1;
    hover=rise=viewX=viewY=0;
  }
  function step(by){
    manual();
    target+=by;
    update();
  }
  spin.addEventListener('click',()=>{
    if(reduced.matches){step(PI/4);return;}
    if(turn){target=angle;turn=null;return;}
    manual();
    turn={progress:0,start:angle};
    update();
  });
  art.addEventListener('keydown',e=>{
    if(!render)return;
    switch(e.key){
      case 'ArrowLeft':case 'ArrowDown':step(-PI/12);break;
      case 'ArrowRight':case 'ArrowUp':step(PI/12);break;
      case 'Enter':case ' ':spin.click();break;
      case 'Home':manual();target=angle-Math.atan2(sin(angle),cos(angle));tiltTarget=0;update();break;
      case 'End':manual();target=TAU*359/360;tiltTarget=0;update();break;
      default:return;
    }
    e.preventDefault();
  });
  art.addEventListener('pointerdown',e=>{
    if(!render||!e.isPrimary||e.button!==0)return;
    if(!reduced.matches){angle+=viewX;tilt+=viewY;}
    manual();
    target=angle;tiltTarget=tilt;
    drag={id:e.pointerId,x:e.clientX,y:e.clientY,angle,tilt,width:art.clientWidth,moved:false};
    art.setPointerCapture(e.pointerId);
    art.classList.add('dragging');
    update();
  });
  art.addEventListener('pointermove',e=>{
    if(!render)return;
    if(drag && drag.id===e.pointerId){
      const dx=e.clientX-drag.x, dy=e.clientY-drag.y;
      if(!drag.moved && Math.hypot(dx,dy)<4)return;
      drag.moved=true;
      target=drag.angle+dx*TAU/(.92*drag.width);
      if(e.pointerType!=='touch')tiltTarget=clamp(drag.tilt+dy*3.5/drag.width,-.95,1.05);
      update();
    }else if(!drag && e.pointerType==='mouse' && !reduced.matches && !turn && swap===1){
      const rect=art.getBoundingClientRect();
      hover=((e.clientX-rect.left)/rect.width-.5)*.46;
      rise=((e.clientY-rect.top)/rect.height-.5)*.21;
      update();
    }
  });
  function endDrag(e){
    if(!drag||drag.id!==e.pointerId)return;
    const tap=!drag.moved && e.type==='pointerup';
    drag=null;art.classList.remove('dragging');
    if(tap) step(PI/6);
    else update();
  }
  for(const name of ['pointerup','pointercancel','lostpointercapture']) art.addEventListener(name,endDrag);
  art.addEventListener('pointerleave',()=>{hover=rise=0;update();});
  if('IntersectionObserver' in window){
    new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;suspend();}).observe(art);
  }
  if('ResizeObserver' in window) new ResizeObserver(resize).observe(art);
  window.addEventListener('resize',resize,{passive:true});
  document.addEventListener('visibilitychange',suspend);
  if(reduced.addEventListener)reduced.addEventListener('change',()=>{if(render){describe();update();}});
  function fallback(){
    render=null;
    suspend();reset();
    art.classList.remove('live');
    for(const name of ['tabindex','role','title','aria-label','aria-describedby','aria-valuemin','aria-valuemax','aria-valuenow','aria-valuetext']) art.removeAttribute(name);
    spin.hidden=true;
  }
  function start(){
    try{
      render=makeRenderer(canvas);
      if(render) resize();
    }catch(e){fallback();}
  }
  canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();fallback();});
  canvas.addEventListener('webglcontextrestored',start);
  start();

})();

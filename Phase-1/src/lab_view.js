import * as T from 'three';
import {OrbitControls} from 'three/addons/controls/OrbitControls.js';
import {GLTFLoader} from 'three/addons/loaders/GLTFLoader.js';

const cache={}, host=document.getElementById('space'), canvas=document.getElementById('view3');
let renderer,camera,scene,orbit,active=null,layer='life',request=0,queue,frame=-1;
let clock=0.28,paused=true,marker=new T.Group(),measure=null;
function light(c,z,p){
 let a=new T.DirectionalLight(c,z);a.position.set(...p);scene.add(a);
}
function init(){
 if(renderer)return;
 renderer=new T.WebGLRenderer({canvas,alpha:true,antialias:true,powerPreference:'low-power'});
 renderer.setPixelRatio(Math.min(window.devicePixelRatio||1,1.65));
 renderer.toneMapping=T.ACESFilmicToneMapping;renderer.toneMappingExposure=1.09;
 camera=new T.OrthographicCamera(-6.6,6.6,3.6,-3.6,.1,90);
 scene=new T.Scene();
 scene.add(new T.HemisphereLight(0xfafaff,0xb6bdcb,1.53));
 light(0xffedd2,2.5,[4.8,8.5,6.1]);light(0xbee8ff,2.2,[-3.,4.5,-7.]);light(0xc6e5e2,.55,[-5,3,1]);
 orbit=new OrbitControls(camera,canvas);orbit.enableDamping=false;orbit.enablePan=false;orbit.enableZoom=false;
 orbit.minPolarAngle=.08;orbit.maxPolarAngle=2.62;
 orbit.addEventListener('change',draw);
 new ResizeObserver(fit).observe(host);
 scene.add(marker);fit();
}
function reset(){
 if(!renderer)return;
 camera.zoom=1;
 const p=layer==='axial'?[2.,2.72,0]:[-.876,1.77,0];
 orbit.target.set(...p);camera.position.set(p[0]+(layer==='axial'?2.2:.52),p[1]+(layer==='axial'?4.:2.6),18.);
 camera.lookAt(orbit.target);orbit.update();fit();
}
function fit(){
 if(!renderer||host.clientWidth<=0||host.clientHeight<=0)return;
 const w=host.clientWidth,h=host.clientHeight;
 renderer.setSize(w,h,false);
 const span=layer==='axial'?Math.max(3.82,1.78*w/h):Math.max(12.68,4.78*w/h);
 camera.left=-span/2;camera.right=span/2;camera.top=span*h/(2*w);camera.bottom=-camera.top;
 camera.updateProjectionMatrix();draw();
}
async function load(key){
 if(cache[key])return cache[key];
 if(!window.TITAN_mesh?.[key])throw Error('Optional 3D archive absent');
 const str=atob(window.TITAN_mesh[key]),bytes=new Uint8Array(str.length);
 for(let i=0;i<str.length;i++)bytes[i]=str.charCodeAt(i);
 const blob=new Blob([bytes]);const ab=await new Response(blob.stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
 const asset=await new GLTFLoader().parseAsync(ab,'');
 const root=asset.scene;
 let mixer=null,skin=null;
 if(asset.animations.length){
  mixer=new T.AnimationMixer(root);mixer.clipAction(asset.animations[0]).play();
 }
 root.traverse(o=>{if(o.morphTargetInfluences?.length>=2)skin=o;});
 return cache[key]={root,mixer,skin,body:root.getObjectByName('Body')};
}
function setFrame(){
 if(!active)return;
 if(active.mixer){
  active.mixer.setTime(clock);active.root.position.x=-2.05*clock;
 }else active.root.position.x=-.574;
 active.root.updateMatrixWorld(true);
 if(active.body){
  active.body.matrixWorld.decompose(marker.position,marker.quaternion,marker.scale);
 }
}
function draw(){
 if(!renderer||!active||host.hidden||host.clientWidth<1)return;
 setFrame();
 renderer.render(scene,camera);
}
function finishMarker(){
 for(const t of marker.children){t.geometry?.dispose();t.material?.dispose()}
 marker.clear();
}
function showMark(mark){
 finishMarker();
 if(!mark)return;
 const start=new T.Vector3(mark.x,mark.z,.0);
 let end=new T.Vector3(mark.x,mark.tip,.0);
 const hue=0xffc260;
 function glow(rad,p,color){
  let m=new T.Mesh(new T.SphereGeometry(rad,20,14),new T.MeshBasicMaterial({color,depthTest:false,toneMapped:false}));m.position.copy(p);m.renderOrder=8;marker.add(m)
 }
 const r=layer==='axial'?.022:.051;
 const cord=new T.Mesh(new T.CylinderGeometry(r*.19,r*.19,start.distanceTo(end),10),new T.MeshBasicMaterial({color:hue,transparent:true,opacity:.95,depthTest:false,toneMapped:false}));
 cord.position.copy(start).lerp(end,.5);cord.renderOrder=7;marker.add(cord);
 glow(.72*r,start,0xf0f8ff);glow(r,end,hue);
}
function animate(t){
 if(paused)return;
 if(frame>0)clock=(clock+Math.min(.1,(t-frame)/1000))%1.32;
 frame=t;draw();queue=requestAnimationFrame(animate)
}
function pause(){paused=true;frame=-1;cancelAnimationFrame(queue)}
async function set(key,weights,mark,walking){
 let id=++request;
 try{
  if(key!==layer){pause();host.classList.remove('ready')}
  init();
  const model=await load(key);
  if(id!==request)return;
  let swap=model!==active;
  if(swap&&active)scene.remove(active.root);
  active=model;layer=key;
  if(swap){scene.add(active.root);reset()}
  if(!walking){pause();clock=.28}
  if(model.skin){model.skin.morphTargetInfluences[0]=weights[0];model.skin.morphTargetInfluences[1]=weights[1]}
  showMark(mark);draw();
  host.classList.add('ready');host.dataset.layer=key;
 }catch(err){if(id===request){host.classList.remove('ready');host.dataset.layer='poster';window.dispatchEvent(new Event('titan-no3d'))}}
}
function zoom(x){
 if(!camera)return;
 camera.zoom=Math.min(3.9,Math.max(.7,camera.zoom*x));camera.updateProjectionMatrix();draw();
}
window.TitanView={set,fit,reset,zoom,pause,toggle(){if(!active?.mixer)return false;if(paused){paused=false;animate(performance.now());return true}pause();return false},hide(){request++;pause()},get time(){return clock}};
import * as T from 'three'
import {OrbitControls} from 'three/examples/jsm/controls/OrbitControls.js'
import {GLTFLoader} from 'three/examples/jsm/loaders/GLTFLoader.js'
const $=id=>document.getElementById(id), stage=$('stage'),status=$('loading'),choice=$('model'),play=$('play'),time=$('time')
const notes={animated:'Illustrative 1.32 s stride. Soft tissue, color and movement are hypothetical.',axial:'Anatomical proxies for the back and its supporting structures. Reconstructed geometry.',tall:'Tall array · 3 sacral and 10 dorsal posts. Static cases at 76.2% height. Displacements amplified 16×.',short:'Short array · matched attachment fractions at 76.2%. Displacements amplified 16×. These cases are separate from the swap experiment.'}
function init(){
 const scene=new T.Scene(),cam=new T.OrthographicCamera(-1,1,1,-1,.001,200),renderer=new T.WebGLRenderer({canvas:$('scene'),alpha:true,antialias:true})
 renderer.setPixelRatio(Math.min(devicePixelRatio,2));const controls=new OrbitControls(cam,renderer.domElement)
 controls.minZoom=.5;controls.maxZoom=18
 scene.add(new T.HemisphereLight(0xf6ffff,0xffe6bb,1.65))
 for(let [x,y,z,k] of [[3,6,5,2.1],[-3,4,-3,2]]){let light=new T.DirectionalLight(0xffffff,k);light.position.set(x,y,z);scene.add(light)}
 let obj,mixer,duration,serial=0,playing=false,last,position=0
 const render=()=>renderer.render(scene,cam)
 controls.addEventListener('change',render)
 function reset(){
 const w=stage.clientWidth,h=stage.clientHeight;renderer.setSize(w,h,false)
 if(!obj)return
 const bounds=new T.Box3().setFromObject(obj,true),size=bounds.getSize(new T.Vector3()),center=bounds.getCenter(new T.Vector3())
 const half=Math.max(size.y+.16*size.z,(size.x+.15*size.z)*h/w)*.62
 cam.left=-half*w/h;cam.right=-cam.left;cam.top=half;cam.bottom=-half;cam.zoom=1;cam.updateProjectionMatrix()
 controls.target.copy(center);cam.position.copy(center).add(new T.Vector3(.1,.11,1).multiplyScalar(size.length()*2));controls.update();render()
 }
 new ResizeObserver(reset).observe(stage);$('reset').onclick=reset
 function seek(t){position=t;mixer.setTime(t*duration);time.value=t*1000;render()}
 function pause(){playing=false;play.textContent='Play'}
 function tick(now){if(!playing)return;seek((position+(now-last)/1000/duration)%1);last=now;requestAnimationFrame(tick)}
 play.onclick=()=>{if(playing)return pause();playing=true;play.textContent='Pause';last=performance.now();requestAnimationFrame(tick)}
 time.oninput=()=>{pause();seek(+time.value/1000)}
 async function load(){
 const id=++serial,key=choice.value;pause();time.hidden=play.hidden=true;status.hidden=false;status.textContent='Loading '+choice.selectedOptions[0].textContent+'…'
 $('description').textContent=notes[key]
 if(obj){scene.remove(obj);obj.traverse(m=>{m.geometry?.dispose();m.material?.normalMap?.dispose();m.material?.dispose()});obj=null;render()}
 try{
 const response=await fetch(key+'.bin');if(!response.ok)throw Error('Model unavailable')
 const buffer=await new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer()
 if(id!==serial)return
 const glb=await new GLTFLoader().parseAsync(buffer,'')
 if(id!==serial)return
 obj=glb.scene;scene.add(obj);reset()
 if(glb.animations.length){mixer=new T.AnimationMixer(obj);const clip=glb.animations[0];duration=clip.duration;const action=mixer.clipAction(clip);action.play();time.hidden=play.hidden=false;seek(0)}
 status.hidden=true;stage.dataset.ready=key
 }catch(e){if(id===serial)status.textContent='Model unavailable. Try a recent browser and reload.';console.error(e)}
 }
 choice.onchange=load;load()
}
try{init()}catch(e){status.textContent='3D requires WebGL 2. The experiments below work without it.'}




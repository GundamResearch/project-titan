const fs=require('fs'),path=require('path'),validator=require('gltf-validator');
const root=process.env.TITAN_3D,dir=path.join(root,'Exports');
(async()=>{let results={};
for(const f of fs.readdirSync(dir).filter(x=>x.endsWith('.glb'))){
 const b=await validator.validateBytes(new Uint8Array(fs.readFileSync(path.join(dir,f))),{maxIssues:80,uri:f});
 results[f]=b;console.log(f,b.issues.numErrors,b.issues.numWarnings,JSON.stringify([...new Set(b.issues.messages.map(o=>o.code))]));
}
fs.writeFileSync(path.join(root,'QA/Khronos.json'),JSON.stringify(results,null,2));if(Object.values(results).some(v=>v.issues.numErrors))process.exitCode=1;})();
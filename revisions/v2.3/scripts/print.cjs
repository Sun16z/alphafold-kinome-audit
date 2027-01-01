const {chromium}=require('playwright-core'),path=require('path'),{pathToFileURL}=require('url');
(async()=>{
let b=await chromium.launch({executablePath:process.env.CHROMIUM_PATH,headless:true,args:['--disable-background-networking']});
try {
let p=await b.newPage();
let stem=path.resolve(__dirname,'../manuscript/CDL006_v2.3');
await p.emulateMedia({media:'print'});
await p.goto(pathToFileURL(stem+'.html').href);
await p.evaluate(()=>document.fonts.ready);
let report=await p.evaluate(()=>[...document.querySelectorAll('section')].map((s,i)=>{let m=s.querySelector('main');return [i+1,Math.round(s.querySelector('footer').getBoundingClientRect().top-m.getBoundingClientRect().bottom),m.scrollWidth-m.clientWidth]}));
console.log(report);
if(report.some(v=>v[1]<8||v[2]>1))throw Error('Content exceeds print bounds');
await p.pdf({path:stem+'.pdf',printBackground:true,preferCSSPageSize:true,tagged:true,outline:true});
}finally{await b.close()}
})();

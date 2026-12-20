
"use strict";
/* ==================================================================
   DNA Studio — telefonda plazmid haritası, dizisi ve feature'ları
   ================================================================== */

var COMP={A:'T',T:'A',G:'C',C:'G',N:'N',R:'Y',Y:'R',S:'S',W:'W',K:'M',M:'K',
          B:'V',V:'B',D:'H',H:'D',U:'A'};
function comp(c){ return COMP[c]||'N'; }
function rc(s){var o='',i;for(i=s.length-1;i>=0;i--)o+=comp(s[i]);return o;}

var CODON={};
(function(){var b='TCAG',a='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',i=0,x,y,z;
 for(x=0;x<4;x++)for(y=0;y<4;y++)for(z=0;z<4;z++)CODON[b[x]+b[y]+b[z]]=a[i++];})();
function translate(s){var o='',i;for(i=0;i+2<s.length;i+=3)o+=CODON[s.substr(i,3)]||'X';return o;}

var TYPECOL={'CDS':'#9b7ede','gene':'#8e9bd8','ORF':'#7f8c99',
 'promoter':'#5cb85c','terminator':'#e57373','polyA_signal':'#d88ec4',
 'rep_origin':'#f3c344','LTR':'#f0a04b','enhancer':'#66bb6a','regulatory':'#66bb6a',
 'primer_bind':'#6fc3e8','misc_feature':'#95a5b4','protein_bind':'#b48ead',
 'sig_peptide':'#c0a080','mat_peptide':'#a3b18a','intron':'#7a8b99','exon':'#8e9bd8',
 "5'UTR":'#9fb0bd',"3'UTR":'#9fb0bd','tRNA':'#86b7a0','rRNA':'#86b7a0','ncRNA':'#86b7a0',
 'mobile_element':'#c98f6b','repeat_region':'#9a8c98','linker':'#b0a8c9'};
function colFor(f){ return f.color||TYPECOL[f.type]||'#8795a3'; }
var FTYPES=['CDS','gene','promoter','terminator','rep_origin','LTR','enhancer','primer_bind',
            'polyA_signal','protein_bind','repeat_region','linker','misc_feature'];

var ENZDB=[
"AatII|GACGTC|5|1|rCut|5,50,50,100|80|37|N,N,B",
"Acc65I|GGTACC|1|5|r3.1|10,75,100,25|65|37|N,S,S",
"AccI|GTMKAC|2|4|rCut|50,50,10,100|80|37|N,N,BO",
"AciI|CCGC|1|3|rCut|5,25,100,100|65|37|N,N,B",
"AclI|AACGTT|2|4|rCut|5,5,5,100|No|37|N,N,B",
"AcuI|CTGAAG|22|20|rCut|50,100,50,100|65|37|N,N,N",
"AfeI|AGCGCT|3|3|rCut|25,100,25,100|65|37|N,N,B",
"AflII|CTTAAG|1|5|rCut|50,100,10,100|65|37|N,N,N",
"AflIII|ACRYGT|1|5|r3.1|10,50,100,50|80|37|N,N,N",
"AgeI|ACCGGT|1|5|rCut|100,50,10,100|65|37|N,N,B",
"AhdI|GACNNNNNGTC|6|5|rCut|25,25,10,100|65|37|N,N,S",
"AleI|CACNNNNGTG|5|5|rCut|5,5,5,100|65|37|N,N,I",
"AluI|AGCT|2|2|rCut|25,100,50,100|80|37|N,N,N",
"AlwNI|CAGNNNCTG|6|3|rCut|10,100,50,100|80|37|N,BO,N",
"ApaI|GGGCCC|5|1|rCut|25,25,5,100|65|37|N,BO,BO",
"ApaLI|GTGCAC|1|5|rCut|100,100,10,100|No|37|N,N,BO",
"ApeKI|GCWGC|1|4|r3.1|25,50,100,10|No|75|N,N,BO",
"ApoI|RAATTY|1|5|rCut|10,100,10,100|80|37|N,N,N",
"AscI|GGCGCGCC|2|6|rCut|5,10,10,100|80|37|N,N,B",
"AseI|ATTAAT|2|4|r3.1|5,50,100,10|65|37|N,N,N",
"AsiSI|GCGATCGC|5|3|rCut|100,100,25,100|80|37|N,N,B",
"AvaI|CYCGRG|1|5|rCut|5,100,25,100|80|37|N,N,B",
"AvaII|GGWCC|1|4|rCut|50,75,10,100|80|37|N,BO,BO",
"AvrII|CCTAGG|1|5|rCut|100,50,50,100|No|37|N,N,N",
"BaeGI|GKGCMC|5|1|r3.1|75,75,100,25|80|37|N,N,N",
"BamHI|GGATCC|1|5|r3.1|75,100,100,100|No|37|N,N,N",
"BanI|GGYRCC|1|5|rCut|10,25,5,100|65|37|N,S,S",
"BanII|GRGCYC|5|1|rCut|100,100,50,100|80|37|N,N,N",
"BbsI|GAAGAC|8|12|r2.1|100,100,25,75|65|37|N,N,N",
"BbvCI|CCTCAGC|2|5|rCut|10,100,50,100|No|37|N,N,I",
"BbvI|GCAGC|13|17|rCut|100,100,25,100|65|37|N,N,N",
"BccI|CCATC|9|10|rCut|100,50,10,100|65|37|N,N,N",
"BceAI|ACGGC|17|19|r3.1|100,100,100,100|65|37|N,N,B",
"BciVI|GTATCC|12|11|rCut|100,25,5,100|80|37|N,N,N",
"BclI|TGATCA|1|5|r3.1|50,100,100,75|No|37|B,N,N",
"BcoDI|GTCTC|6|10|rCut|50,75,75,100|No|37|N,N,S",
"BfaI|CTAG|1|3|rCut|5,10,5,100|80|37|N,N,N",
"BfuAI|ACCTGC|10|14|r3.1|5,25,100,10|65|50|N,N,I",
"BglI|GCCNNNNNGGC|7|4|r3.1|10,25,100,10|65|37|N,N,S",
"BglII|AGATCT|1|5|r3.1|10,10,100,5|No|37|N,N,N",
"BlpI|GCTNAGC|2|5|rCut|50,100,10,100|No|37|N,N,N",
"BmgBI|CACGTC|3|3|r3.1|5,10,100,10|65|37|N,N,B",
"BmrI|ACTGGG|11|10|r2.1|75,100,75,100|65|37|N,N,N",
"BmtI|GCTAGC|5|1|rCut|50,100,10,100|65|37|N,N,N",
"BpmI|CTGGAG|22|20|r3.1|75,100,100,100|65|37|N,N,N",
"Bpu10I|CCTNAGC|2|5|r3.1|10,25,100,25|80|37|N,N,N",
"BpuEI|CTTGAG|22|20|rCut|50,100,50,100|65|37|N,N,N",
"BsaAI|YACGTR|3|3|rCut|100,100,100,100|No|37|N,N,B",
"BsaBI|GATNNNNATC|5|5|rCut|50,100,75,100|80|60|BO,N,S",
"BsaHI|GRCGYC|2|4|rCut|50,100,100,100|80|37|N,S,B",
"BsaI|GGTCTC|7|11|rCut|100,100,100,100|80|37|N,I,S",
"BsaJI|CCNNGG|1|5|rCut|50,100,100,100|80|60|N,N,N",
"BsaWI|WCCGGW|1|5|rCut|10,100,50,100|80|60|N,N,N",
"BseRI|GAGGAG|16|14|rCut|100,100,75,100|80|37|N,N,N",
"BseYI|CCCAGC|1|5|r3.1|10,50,100,50|80|37|N,N,BO",
"BsgI|GTGCAG|22|20|rCut|25,50,25,100|65|37|N,N,N",
"BsiEI|CGRYCG|4|2|rCut|25,50,5,100|No|60|N,N,B",
"BsiHKAI|GWGCWC|5|1|rCut|25,100,100,100|No|65|N,N,N",
"BsiWI|CGTACG|1|5|r3.1|25,50,100,25|80|55|N,N,B",
"BslI|CCNNNNNNNGG|7|4|rCut|50,75,100,100|No|37|N,S,S",
"BsmAI|GTCTC|6|10|rCut|50,100,100,100|No|37|N,N,S",
"BsmBI|CGTCTC|7|11|r3.1|5,50,100,25|80|55|N,N,B",
"BsmFI|GGGAC|15|19|rCut|25,50,50,100|80|37|N,BO,BO",
"BsmI|GAATGC|7|5|rCut|25,100,5,100|80|65|N,N,N",
"BsoBI|CYCGRG|1|5|rCut|25,100,100,100|80|37|N,N,N",
"Bsp1286I|GDGCHC|5|1|rCut|25,25,25,100|65|37|N,N,N",
"BspCNI|CTCAG|14|12|rCut|100,75,10,100|80|37|N,N,N",
"BspEI|TCCGGA|1|5|r3.1|5,10,100,5|80|37|BO,N,I",
"BspHI|TCATGA|1|5|rCut|10,50,25,100|80|37|I,N,N",
"BspMI|ACCTGC|10|14|r3.1|10,50,100,10|65|37|N,N,N",
"BspQI|GCTCTTC|8|11|r3.1|100,100,100,100|80|50|N,N,N",
"BsrBI|CCGCTC|3|3|rCut|50,100,100,100|80|37|N,N,S",
"BsrDI|GCAATG|8|6|r2.1|10,100,75,25|80|37|N,N,N",
"BsrFI|RCCGGY|1|5|rCut|25,25,0,100|No|37|N,N,B",
"BsrGI|TGTACA|1|5|rCut|10,100,100,100|80|37|N,N,N",
"BsrI|ACTGG|6|4|r3.1|5,50,100,10|80|65|N,N,N",
"BssHII|GCGCGC|1|5|rCut|100,100,100,100|65|37|N,N,B",
"BssSI|CACGAG|1|5|rCut|10,25,5,100|No|37|N,N,N",
"BstAPI|GCANNNNNTGC|7|4|rCut|50,100,25,100|80|60|N,N,S",
"BstBI|TTCGAA|2|4|rCut|75,100,10,100|No|65|N,N,B",
"BstEII|GGTNACC|1|6|rCut|5,10,5,100|No|37|N,N,N",
"BstNI|CCWGG|2|3|r3.1|10,100,100,75|No|60|N,N,N",
"BstUI|CGCG|2|2|rCut|50,100,25,100|No|60|N,N,B",
"BstXI|CCANNNNNNTGG|8|4|r3.1|5,50,100,25|80|37|N,S,N",
"BstYI|RGATCY|1|5|rCut|25,100,75,100|No|60|N,N,N",
"BstZ17I|GTATAC|3|3|rCut|100,100,10,100|No|37|N,N,S",
"Bsu36I|CCTNAGG|2|5|rCut|25,100,100,100|80|37|N,N,N",
"BtgI|CCRYGG|1|5|rCut|50,100,100,100|80|37|N,N,N",
"BtgZI|GCGATG|16|20|rCut|10,25,5,100|80|37|N,N,I",
"BtsCI|GGATG|7|5|rCut|10,100,25,100|80|50|N,N,N",
"BtsI|GCAGTG|8|6|rCut|100,100,25,100|No|37|N,N,N",
"BtsIMutI|CAGTG|7|5|rCut|100,50,10,100|80|55|N,N,N",
"Cac8I|GCNNGC|3|3|rCut|50,75,100,100|65|37|N,N,S",
"ClaI|ATCGAT|2|4|rCut|10,50,50,100|65|37|BO,N,B",
"CviKI-1|RGCY|2|2|rCut|25,100,100,100|No|37|N,N,N",
"CviQI|GTAC|1|3|r3.1|75,100,100,75|No|25|N,N,N",
"DdeI|CTNAG|1|4|rCut|75,100,100,100|65|37|N,N,N",
"DpnI|GATC|2|2|rCut|100,100,75,100|80|37|N,N,BO",
"DpnII|GATC|0|4|DpnII|25,25,100,25|65|37|B,N,N",
"DraI|TTTAAA|3|3|rCut|75,75,50,100|65|37|N,N,N",
"DraIII|CACNNNGTG|6|3|rCut|5,50,10,100|No|37|N,N,I",
"DrdI|GACNNNNNNGTC|7|5|rCut|25,50,10,100|65|37|N,N,S",
"EaeI|YGGCCR|1|5|rCut|10,50,5,100|65|37|N,BO,BO",
"EagI|CGGCCG|1|5|rCut|25,100,100,100|65|37|N,N,B",
"EarI|CTCTTC|7|10|rCut|50,10,5,100|65|37|N,N,I",
"EciI|GGCGGA|17|15|rCut|100,50,50,100|65|37|N,N,S",
"Eco53kI|GAGCTC|3|3|rCut|100,100,5,100|65|37|N,N,S",
"EcoNI|CCTNNNNNAGG|5|6|rCut|50,100,75,100|65|37|N,N,N",
"EcoO109I|RGGNCCY|2|5|rCut|50,100,50,100|65|37|N,BO,N",
"EcoP15I|CAGCAG|31|33|r3.1+ATP|75,100,100,100|65|37|N,N,N",
"EcoRI|GAATTC|1|5|EcoRI|25,100,50,50|65|37|N,N,S",
"EcoRV|GATATC|3|3|r3.1|10,50,100,10|80|37|N,N,S",
"Esp3I|CGTCTC|7|11|rCut|100,100,5,100|65|37|N,N,B",
"FatI|CATG|0|4|r2.1|10,100,50,50|80|55|N,N,N",
"FauI|CCCGC|9|11|rCut|100,50,10,100|65|55|N,N,B",
"Fnu4HI|GCNGC|2|3|rCut|5,5,5,100|No|37|N,N,BO",
"FokI|GGATG|14|18|rCut|100,100,75,100|65|37|N,I,I",
"FseI|GGCCGGCC|6|2|rCut|100,75,5,100|65|37|N,S,B",
"FspI|TGCGCA|3|3|rCut|10,100,10,100|No|37|N,N,B",
"HaeII|RGCGCY|5|1|rCut|25,100,10,100|80|37|N,N,B",
"HaeIII|GGCC|2|2|rCut|50,100,25,100|80|37|N,N,N",
"HgaI|GACGC|10|15|r1.1|100,100,25,100|65|37|N,N,B",
"HhaI|GCGC|3|1|rCut|25,100,100,100|65|37|N,N,B",
"HinP1I|GCGC|1|3|rCut|100,100,100,100|65|37|N,N,B",
"HincII|GTYRAC|3|3|rCut|25,100,100,100|65|37|N,N,S",
"HindIII|AAGCTT|1|5|r2.1|25,100,50,50|80|37|N,N,N",
"HinfI|GANTC|1|4|rCut|50,100,100,100|80|37|N,N,S",
"HpaI|GTTAAC|3|3|rCut|5,75,25,100|No|37|N,N,S",
"HpaII|CCGG|1|3|rCut|100,50,5,100|80|37|N,N,B",
"HphI|GGTGA|13|12|rCut|50,50,5,100|65|37|B,B,N",
"Hpy166II|GTNNAC|3|3|rCut|100,100,50,100|65|37|N,N,BO",
"Hpy188I|TCNGA|3|2|rCut|25,100,50,100|65|37|BO,N,N",
"Hpy188III|TCNNGA|2|4|rCut|100,100,10,100|65|37|BO,N,BO",
"HpyAV|CCTTC|11|10|rCut|100,100,25,100|65|37|N,N,I",
"HpyCH4III|ACNGT|3|2|rCut|100,25,5,100|65|37|N,N,N",
"HpyCH4IV|ACGT|1|3|rCut|100,50,25,100|65|37|N,N,B",
"HpyCH4V|TGCA|2|2|rCut|50,50,25,100|65|37|N,N,N",
"KasI|GGCGCC|1|5|rCut|50,100,50,100|65|37|N,N,B",
"KpnI|GGTACC|5|1|rCut|100,25,5,100|No|37|N,N,N",
"MboI|GATC|0|4|rCut|75,100,100,100|65|37|B,N,N",
"MboII|GAAGA|13|12|rCut|100,100,50,100|65|37|BO,N,N",
"MfeI|CAATTG|1|5|rCut|75,25,5,100|No|37|N,N,N",
"MluCI|AATT|0|4|rCut|100,10,10,100|No|37|N,N,N",
"MluI|ACGCGT|1|5|rCut|25,100,100,100|No|37|N,N,B",
"MlyI|GAGTC|10|10|rCut|50,50,10,100|65|37|N,N,N",
"MmeI|TCCRAC|26|24|rCut|50,100,50,100|65|37|N,N,BO",
"MnlI|CCTC|11|10|rCut|75,100,50,100|65|37|N,N,N",
"MscI|TGGCCA|3|3|rCut|25,100,100,100|80|37|N,BO,N",
"MseI|TTAA|1|3|rCut|75,100,75,100|65|37|N,N,N",
"MslI|CAYNNNNRTG|5|5|rCut|50,50,5,100|80|37|N,N,N",
"MspA1I|CMGCKG|3|3|rCut|10,50,10,100|65|37|N,N,BO",
"MspI|CCGG|1|3|rCut|75,100,50,100|No|37|N,N,N",
"MwoI|GCNNNNNNNGC|7|4|rCut|5,100,100,100|No|60|N,N,S",
"NaeI|GCCGGC|3|3|rCut|25,25,5,100|No|37|N,N,B",
"NarI|GGCGCC|2|4|rCut|100,100,10,100|65|37|N,N,B",
"NciI|CCSGG|2|3|rCut|100,25,10,100|No|37|N,N,I",
"NcoI|CCATGG|1|5|r3.1|100,100,100,100|80|37|N,N,N",
"NdeI|CATATG|2|4|rCut|75,100,100,100|65|37|N,N,N",
"NgoMIV|GCCGGC|1|5|rCut|100,50,10,100|No|37|N,N,B",
"NheI|GCTAGC|1|5|rCut|100,25,10,100|80|37|N,N,S",
"NlaIII|CATG|4|0|rCut|5,5,5,100|65|37|N,N,N",
"NlaIV|GGNNCC|3|3|rCut|10,10,10,100|65|37|N,BO,BO",
"NmeAIII|GCCGAG|27|25|rCut|10,10,5,100|65|37|N,N,N",
"NotI|GCGGCCGC|2|6|r3.1|5,50,100,25|65|37|N,N,B",
"NruI|TCGCGA|3|3|rCut|0,25,50,100|No|37|BO,N,B",
"NsiI|ATGCAT|5|1|r3.1|10,75,100,25|65|37|N,N,N",
"NspI|RCATGY|5|1|rCut|100,100,5,100|65|37|N,N,N",
"PacI|TTAATTAA|5|3|rCut|100,75,10,100|65|37|N,N,N",
"PaeR7I|CTCGAG|1|5|rCut|25,100,10,100|No|37|N,N,B",
"PaqCI|CACCTGC|11|15|rCut|10,100,10,100|65|37|N,N,I",
"PciI|ACATGT|1|5|r3.1|50,75,100,50|80|37|N,N,N",
"PflFI|GACNNNGTC|4|5|rCut|25,100,25,100|65|37|N,N,N",
"PflMI|CCANNNNNTGG|7|4|r3.1|0,100,100,50|65|37|N,BO,N",
"PleI|GAGTC|9|10|rCut|25,50,25,100|65|37|N,N,S",
"PluTI|GGCGCC|5|1|rCut|100,25,5,100|65|37|N,N,B",
"PmeI|GTTTAAAC|4|4|rCut|5,50,10,100|65|37|N,N,S",
"PmlI|CACGTG|3|3|rCut|100,50,5,100|65|37|N,N,B",
"PpuMI|RGGWCCY|2|5|rCut|5,5,5,100|No|37|N,BO,N",
"PshAI|GACNNNNGTC|5|5|rCut|25,50,10,100|65|37|N,N,S",
"PsiI|TTATAA|3|3|rCut|25,50,10,100|65|37|N,N,N",
"PspGI|CCWGG|0|5|rCut|25,100,50,100|No|75|N,B,N",
"PspOMI|GGGCCC|1|5|rCut|10,10,5,100|65|37|N,I,BO",
"PspXI|VCTCGAGB|2|6|rCut|5,100,25,100|No|37|N,N,I",
"PstI|CTGCAG|5|1|r3.1|75,75,100,50|80|37|N,N,N",
"PvuI|CGATCG|4|2|rCut|25,100,100,100|No|37|N,N,N",
"PvuII|CAGCTG|3|3|r3.1|50,100,100,100|No|37|N,N,N",
"RsaI|GTAC|2|2|rCut|25,50,5,100|No|37|N,N,S",
"RsrII|CGGWCCG|2|5|rCut|25,75,10,100|65|37|N,N,B",
"SacI|GAGCTC|5|1|rCut|10,50,5,100|65|37|N,N,S",
"SacII|CCGCGG|4|2|rCut|10,100,10,100|65|37|N,N,B",
"SalI|GTCGAC|1|5|r3.1|5,5,100,5|65|37|N,N,B",
"SapI|GCTCTTC|8|11|rCut|75,50,5,100|65|37|N,N,N",
"Sau3AI|GATC|0|4|r1.1|100,50,10,100|65|37|N,N,BO",
"Sau96I|GGNCC|1|4|rCut|50,100,100,100|65|37|N,BO,BO",
"SbfI|CCTGCAGG|6|2|rCut|50,25,5,100|80|37|N,N,N",
"ScaI|AGTACT|3|3|rCut|100,100,10,100|80|37|N,N,N",
"ScrFI|CCNGG|2|3|rCut|100,100,100,100|65|37|N,BO,BO",
"SexAI|ACCWGGT|1|6|rCut|100,75,50,100|65|37|N,B,N",
"SfaNI|GCATC|10|14|r3.1|5,75,100,25|65|37|N,N,S",
"SfcI|CTRYAG|1|5|rCut|75,50,25,100|65|37|N,N,N",
"SfiI|GGCCNNNNNGGCC|8|5|rCut|25,100,50,100|No|50|N,I,S",
"SfoI|GGCGCC|3|3|rCut|50,100,100,100|No|37|N,S,B",
"SgrAI|CRCCGGYG|2|6|rCut|100,100,10,100|65|37|N,N,B",
"SmaI|CCCGGG|3|3|rCut|5,5,5,100|65|37|N,N,B",
"SmlI|CTYRAG|1|5|rCut|25,75,25,100|No|55|N,N,N",
"SnaBI|TACGTA|3|3|rCut|50,50,10,100|80|37|N,N,B",
"SpeI|ACTAGT|1|5|rCut|25,50,10,100|80|37|N,N,N",
"SphI|GCATGC|5|1|r2.1|100,100,50,100|65|37|N,N,N",
"SrfI|GCCCGGGC|4|4|rCut|10,50,0,100|65|37|N,N,B",
"SspI|AATATT|3|3|rCut|25,100,5,100|65|37|N,N,N",
"StuI|AGGCCT|3|3|rCut|50,100,50,100|No|37|N,BO,N",
"StyD4I|CCNGG|0|5|rCut|10,100,100,100|65|37|N,BO,I",
"StyI|CCWWGG|1|5|rCut|25,100,25,100|65|37|N,N,N",
"SwaI|ATTTAAAT|4|4|r3.1|10,10,100,10|65|25|N,N,N",
"TaqI|TCGA|1|3|rCut|50,100,50,100|No|65|BO,N,N",
"TfiI|GAWTC|1|4|rCut|50,100,100,100|No|65|N,N,S",
"TseI|GCWGC|1|4|rCut|75,100,100,100|No|65|N,N,S",
"Tsp45I|GTSAC|0|5|rCut|100,50,5,100|No|65|N,N,N",
"TspMI|CCCGGG|1|5|rCut|50,75,50,100|No|75|N,N,B",
"Tth111I|GACNNNGTC|4|5|rCut|25,100,25,100|No|65|N,N,N",
"XbaI|TCTAGA|1|5|rCut|5,100,75,100|65|37|BO,N,N",
"XcmI|CCANNNNNNNNNTGG|8|7|r2.1|10,100,25,100|65|37|N,N,N",
"XhoI|CTCGAG|1|5|rCut|75,100,100,100|65|37|N,N,I",
"XmaI|CCCGGG|1|5|rCut|25,50,5,100|65|37|N,N,I",
"XmnI|GAANNNNTTC|5|5|rCut|50,75,5,100|65|37|N,N,N",
"ZraI|GACGTC|3|3|rCut|100,25,10,100|80|37|N,N,B"
].join(";");
/* New England Biolabs NEBuffer Performans Tablosu'ndan türetildi: tanıma dizisi,
   üst/alt iplik kesim ofsetleri, önerilen tampon, dört NEBuffer'daki yüzde aktivite,
   ısıyla inaktivasyon, inkübasyon sıcaklığı, Dam/Dcm/CpG metilasyon duyarlılığı. */
var ENZ={}, CUTOFF={}, CUTBOT={}, ENZINFO={};
var NEBUF=['r1.1','r2.1','r3.1','rCutSmart'];
(function(){
  var rows=ENZDB.split(';');
  for(var i=0;i<rows.length;i++){
    var p=rows[i].split('|');
    if(p.length<9) continue;
    var n=p[0];
    ENZ[n]=p[1]; CUTOFF[n]=+p[2]; CUTBOT[n]=+p[3];
    ENZINFO[n]={buf:p[4], act:p[5].split(',').map(Number), heat:p[6],
                temp:+p[7], meth:p[8].split(',')};
  }
})();
var METH={N:'duyarlı değil',B:'bloke',BO:'örtüşen metilasyonla bloke',
          I:'örtüşen metilasyonla zayıflar',S:'bazı örtüşmelerde bloke'};
var ENZLOWER={}; (function(){for(var k in ENZ) ENZLOWER[k.toLowerCase()]=k;})();

var IUPAC={A:'A',C:'C',G:'G',T:'T',R:'[AG]',Y:'[CT]',S:'[GC]',W:'[AT]',K:'[GT]',
M:'[AC]',B:'[CGT]',D:'[AGT]',H:'[ACT]',V:'[ACG]',N:'[ACGT]'};
function iupacRe(p){var o='',i;for(i=0;i<p.length;i++)o+=(IUPAC[p[i]]||'N');return o;}

/* ==================================================================
   KODON KULLANIMI, MUTAGENEZ VE OPTİMİZASYON
   Tablolar: Kazusa CUTG (Nakamura 2000) türevi, python_codon_tables 0.1.18.
   Kullanıcı kendi tablosunu da içe aktarabilir (HIVE-CUTs/CoCoPUTs vb.).
   ================================================================== */
var CUT = {
"h_sapiens":{"n":"Homo sapiens","c":"insan","tax":9606,"t":{"TTT":0.495,"TTC":0.505,"TTA":0.089,"TTG":0.138,"CTT":0.144,"CTC":0.182,"CTA":0.076,"CTG":0.37,"TCT":0.197,"TCC":0.201,"TCA":0.164,"TCG":0.047,"AGT":0.163,"AGC":0.229,"TAT":0.473,"TAC":0.527,"TAA":0.276,"TAG":0.223,"TGA":0.5,"TGT":0.49,"TGC":0.51,"TGG":1,"CCT":0.304,"CCC":0.301,"CCA":0.298,"CCG":0.098,"CAT":0.447,"CAC":0.553,"CAA":0.284,"CAG":0.716,"CGT":0.081,"CGC":0.156,"CGA":0.115,"CGG":0.193,"AGA":0.238,"AGG":0.217,"ATT":0.381,"ATC":0.432,"ATA":0.187,"ATG":1,"ACT":0.263,"ACC":0.329,"ACA":0.305,"ACG":0.103,"AAT":0.502,"AAC":0.498,"AAA":0.464,"AAG":0.536,"GTT":0.2,"GTC":0.229,"GTA":0.13,"GTG":0.441,"GCT":0.28,"GCC":0.381,"GCA":0.251,"GCG":0.087,"GAT":0.498,"GAC":0.502,"GAA":0.459,"GAG":0.541,"GGT":0.172,"GGC":0.314,"GGA":0.271,"GGG":0.243},"p":{"TTT":17.1,"TTC":17.5,"TTA":8.7,"TTG":13.4,"TCT":16.9,"TCC":17.3,"TCA":14.1,"TCG":4,"TAT":12.1,"TAC":13.5,"TAA":0.4,"TAG":0.4,"TGT":10.4,"TGC":10.8,"TGA":0.8,"TGG":11.6,"CTT":14.1,"CTC":17.8,"CTA":7.4,"CTG":36.1,"CCT":19.3,"CCC":19.1,"CCA":18.9,"CCG":6.2,"CAT":11.8,"CAC":14.6,"CAA":14.1,"CAG":35.5,"CGT":4.5,"CGC":8.7,"CGA":6.4,"CGG":10.8,"ATT":16.5,"ATC":18.7,"ATA":8.1,"ATG":21.5,"ACT":14.3,"ACC":17.8,"ACA":16.5,"ACG":5.6,"AAT":18.4,"AAC":18.3,"AAA":27.5,"AAG":31.8,"AGT":14,"AGC":19.7,"AGA":13.3,"AGG":12.1,"GTT":11.7,"GTC":13.4,"GTA":7.7,"GTG":25.9,"GCT":19,"GCC":25.8,"GCA":17,"GCG":5.9,"GAT":24,"GAC":24.3,"GAA":33.6,"GAG":39.7,"GGT":10.8,"GGC":19.8,"GGA":17.1,"GGG":15.4},"src":"Kaynak: CoCoPUTs (HIVE-CUTs, FDA), Eylül 2021 güncellemesi — GenBank+RefSeq CDS.","cds":80831647},
"m_musculus":{"n":"Mus musculus","c":"fare","tax":10090,"t":{"TTT":0.462,"TTC":0.538,"TTA":0.076,"TTG":0.135,"CTT":0.138,"CTC":0.191,"CTA":0.082,"CTG":0.377,"TCT":0.197,"TCC":0.206,"TCA":0.152,"TCG":0.048,"AGT":0.161,"AGC":0.236,"TAT":0.436,"TAC":0.564,"TAA":0.262,"TAG":0.237,"TGA":0.501,"TGT":0.495,"TGC":0.505,"TGG":1,"CCT":0.316,"CCC":0.287,"CCA":0.302,"CCG":0.095,"CAT":0.426,"CAC":0.574,"CAA":0.264,"CAG":0.736,"CGT":0.082,"CGC":0.151,"CGA":0.123,"CGG":0.185,"AGA":0.233,"AGG":0.227,"ATT":0.349,"ATC":0.479,"ATA":0.172,"ATG":1,"ACT":0.256,"ACC":0.333,"ACA":0.307,"ACG":0.104,"AAT":0.447,"AAC":0.553,"AAA":0.416,"AAG":0.584,"GTT":0.184,"GTC":0.245,"GTA":0.127,"GTG":0.444,"GCT":0.298,"GCC":0.369,"GCA":0.249,"GCG":0.085,"GAT":0.461,"GAC":0.539,"GAA":0.426,"GAG":0.574,"GGT":0.178,"GGC":0.316,"GGA":0.269,"GGG":0.237},"p":{"TTT":15.7,"TTC":18.4,"TTA":7.3,"TTG":13.1,"TCT":17.5,"TCC":18.3,"TCA":13.5,"TCG":4.3,"TAT":11.1,"TAC":14.3,"TAA":0.4,"TAG":0.3,"TGT":10.6,"TGC":10.8,"TGA":0.7,"TGG":11.2,"CTT":13.4,"CTC":18.5,"CTA":8,"CTG":36.5,"CCT":20.3,"CCC":18.4,"CCA":19.3,"CCG":6.1,"CAT":11.3,"CAC":15.2,"CAA":13.2,"CAG":36.9,"CGT":4.6,"CGC":8.5,"CGA":6.9,"CGG":10.5,"ATT":14.7,"ATC":20.1,"ATA":7.2,"ATG":21.6,"ACT":14.1,"ACC":18.3,"ACA":16.9,"ACG":5.7,"AAT":16,"AAC":19.7,"AAA":24.3,"AAG":34.1,"AGT":14.4,"AGC":21,"AGA":13.2,"AGG":12.9,"GTT":10.9,"GTC":14.5,"GTA":7.5,"GTG":26.1,"GCT":20.3,"GCC":25.1,"GCA":16.9,"GCG":5.8,"GAT":22.5,"GAC":26.3,"GAA":30.8,"GAG":41.5,"GGT":11.1,"GGC":19.7,"GGA":16.8,"GGG":14.7},"src":"Kaynak: CoCoPUTs (HIVE-CUTs, FDA), Eylül 2021 güncellemesi — GenBank+RefSeq CDS.","cds":64540058},
"c_griseus":{"n":"Cricetulus griseus (CHO)","c":"CHO","tax":10029,"t":{"TTT":0.478,"TTC":0.522,"TTA":0.079,"TTG":0.143,"CTT":0.147,"CTC":0.181,"CTA":0.086,"CTG":0.364,"TCT":0.205,"TCC":0.2,"TCA":0.162,"TCG":0.04,"AGT":0.17,"AGC":0.222,"TAT":0.466,"TAC":0.534,"TAA":0.266,"TAG":0.229,"TGA":0.505,"TGT":0.515,"TGC":0.485,"TGG":1,"CCT":0.328,"CCC":0.281,"CCA":0.315,"CCG":0.076,"CAT":0.46,"CAC":0.54,"CAA":0.276,"CAG":0.724,"CGT":0.088,"CGC":0.142,"CGA":0.129,"CGG":0.176,"AGA":0.24,"AGG":0.226,"ATT":0.371,"ATC":0.452,"ATA":0.177,"ATG":1,"ACT":0.276,"ACC":0.319,"ACA":0.325,"ACG":0.08,"AAT":0.479,"AAC":0.521,"AAA":0.431,"AAG":0.569,"GTT":0.195,"GTC":0.232,"GTA":0.135,"GTG":0.438,"GCT":0.31,"GCC":0.359,"GCA":0.264,"GCG":0.067,"GAT":0.487,"GAC":0.513,"GAA":0.448,"GAG":0.552,"GGT":0.189,"GGC":0.303,"GGA":0.275,"GGG":0.233},"p":{"TTT":16.9,"TTC":18.4,"TTA":7.8,"TTG":14.2,"TCT":18,"TCC":17.5,"TCA":14.2,"TCG":3.5,"TAT":12,"TAC":13.7,"TAA":0.5,"TAG":0.4,"TGT":11.2,"TGC":10.5,"TGA":0.9,"TGG":11.4,"CTT":14.6,"CTC":18,"CTA":8.5,"CTG":36.1,"CCT":20.4,"CCC":17.5,"CCA":19.5,"CCG":4.7,"CAT":12.4,"CAC":14.5,"CAA":13.9,"CAG":36.3,"CGT":4.9,"CGC":7.8,"CGA":7.1,"CGG":9.8,"ATT":15.9,"ATC":19.4,"ATA":7.6,"ATG":22,"ACT":15,"ACC":17.3,"ACA":17.6,"ACG":4.3,"AAT":17.2,"AAC":18.7,"AAA":25.4,"AAG":33.5,"AGT":14.9,"AGC":19.5,"AGA":13.3,"AGG":12.5,"GTT":11.6,"GTC":13.8,"GTA":8.1,"GTG":26.2,"GCT":20.7,"GCC":24,"GCA":17.6,"GCG":4.5,"GAT":23.7,"GAC":24.9,"GAA":32.3,"GAG":39.8,"GGT":11.7,"GGC":18.7,"GGA":17,"GGG":14.4},"src":"Kaynak: CoCoPUTs (HIVE-CUTs, FDA), Eylül 2021 güncellemesi — GenBank+RefSeq CDS.","cds":51464666},
"d_rerio":{"n":"Danio rerio","c":"zebra balığı","tax":7955,"t":{"TTT":0.477,"TTC":0.523,"TTA":0.078,"TTG":0.133,"CTT":0.144,"CTC":0.179,"CTA":0.075,"CTG":0.39,"TCT":0.21,"TCC":0.174,"TCA":0.179,"TCG":0.057,"AGT":0.169,"AGC":0.211,"TAT":0.434,"TAC":0.566,"TAA":0.315,"TAG":0.178,"TGA":0.507,"TGT":0.529,"TGC":0.471,"TGG":1,"CCT":0.328,"CCC":0.228,"CCA":0.317,"CCG":0.127,"CAT":0.437,"CAC":0.563,"CAA":0.293,"CAG":0.707,"CGT":0.123,"CGC":0.163,"CGA":0.123,"CGG":0.116,"AGA":0.283,"AGG":0.193,"ATT":0.347,"ATC":0.479,"ATA":0.174,"ATG":1,"ACT":0.273,"ACC":0.276,"ACA":0.333,"ACG":0.118,"AAT":0.425,"AAC":0.575,"AAA":0.508,"AAG":0.492,"GTT":0.227,"GTC":0.23,"GTA":0.116,"GTG":0.427,"GCT":0.329,"GCC":0.29,"GCA":0.273,"GCG":0.109,"GAT":0.491,"GAC":0.509,"GAA":0.386,"GAG":0.614,"GGT":0.221,"GGC":0.264,"GGA":0.35,"GGG":0.165},"p":{"TTT":16.4,"TTC":18,"TTA":7.2,"TTG":12.2,"TCT":19.1,"TCC":15.8,"TCA":16.3,"TCG":5.2,"TAT":11.3,"TAC":14.7,"TAA":0.5,"TAG":0.3,"TGT":11.2,"TGC":10,"TGA":0.8,"TGG":10.4,"CTT":13.2,"CTC":16.5,"CTA":6.9,"CTG":35.9,"CCT":18.7,"CCC":13,"CCA":18.1,"CCG":7.2,"CAT":11.5,"CAC":14.9,"CAA":14.4,"CAG":34.7,"CGT":6.8,"CGC":9,"CGA":6.8,"CGG":6.4,"ATT":15.7,"ATC":21.6,"ATA":7.9,"ATG":23.6,"ACT":15.8,"ACC":16,"ACA":19.2,"ACG":6.8,"AAT":16.9,"AAC":22.8,"AAA":30.9,"AAG":29.9,"AGT":15.4,"AGC":19.2,"AGA":15.6,"AGG":10.7,"GTT":13.9,"GTC":14.1,"GTA":7.1,"GTG":26.1,"GCT":20.7,"GCC":18.2,"GCA":17.2,"GCG":6.9,"GAT":26,"GAC":26.9,"GAA":27.8,"GAG":44.2,"GGT":13.2,"GGC":15.7,"GGA":20.8,"GGG":9.8},"src":"Kaynak: CoCoPUTs (HIVE-CUTs, FDA), Eylül 2021 güncellemesi — GenBank+RefSeq CDS.","cds":40138358},
"e_coli":{"n":"Escherichia coli K-12","c":"E. coli","tax":83333,"t":{"TTT":0.574,"TTC":0.426,"TTA":0.129,"TTG":0.128,"CTT":0.104,"CTC":0.104,"CTA":0.037,"CTG":0.498,"TCT":0.146,"TCC":0.15,"TCA":0.123,"TCG":0.154,"AGT":0.15,"AGC":0.277,"TAT":0.569,"TAC":0.431,"TAA":0.639,"TAG":0.069,"TGA":0.292,"TGT":0.444,"TGC":0.556,"TGG":1,"CCT":0.159,"CCC":0.123,"CCA":0.191,"CCG":0.528,"CAT":0.571,"CAC":0.429,"CAA":0.346,"CAG":0.654,"CGT":0.382,"CGC":0.401,"CGA":0.064,"CGG":0.097,"AGA":0.037,"AGG":0.02,"ATT":0.509,"ATC":0.42,"ATA":0.071,"ATG":1,"ACT":0.165,"ACC":0.437,"ACA":0.13,"ACG":0.268,"AAT":0.449,"AAC":0.551,"AAA":0.766,"AAG":0.234,"GTT":0.258,"GTC":0.216,"GTA":0.154,"GTG":0.371,"GCT":0.161,"GCC":0.27,"GCA":0.212,"GCG":0.356,"GAT":0.626,"GAC":0.374,"GAA":0.689,"GAG":0.311,"GGT":0.338,"GGC":0.404,"GGA":0.107,"GGG":0.151},"p":{"TTT":22.3,"TTC":16.5,"TTA":13.8,"TTG":13.7,"TCT":8.4,"TCC":8.7,"TCA":7.1,"TCG":8.9,"TAT":16.1,"TAC":12.2,"TAA":2,"TAG":0.2,"TGT":5.1,"TGC":6.4,"TGA":0.9,"TGG":15.2,"CTT":11.1,"CTC":11.1,"CTA":3.9,"CTG":53.1,"CCT":7,"CCC":5.4,"CCA":8.4,"CCG":23.3,"CAT":12.8,"CAC":9.6,"CAA":15.3,"CAG":29,"CGT":21,"CGC":22,"CGA":3.5,"CGG":5.3,"ATT":30.5,"ATC":25.2,"ATA":4.2,"ATG":27.9,"ACT":8.9,"ACC":23.4,"ACA":7,"ACG":14.4,"AAT":17.5,"AAC":21.5,"AAA":33.7,"AAG":10.3,"AGT":8.7,"AGC":16,"AGA":2,"AGG":1.1,"GTT":18.3,"GTC":15.3,"GTA":10.9,"GTG":26.3,"GCT":15.3,"GCC":25.7,"GCA":20.2,"GCG":33.9,"GAT":32.1,"GAC":19.2,"GAA":39.7,"GAG":18,"GGT":24.8,"GGC":29.6,"GGA":7.9,"GGG":11},"src":"Kaynak: CoCoPUTs (HIVE-CUTs, FDA), Eylül 2021 güncellemesi — GenBank+RefSeq CDS.","cds":108223876},
"s_cerevisiae":{"n":"Saccharomyces cerevisiae","c":"maya","tax":4932,"t":{"TAA":0.47,"TAG":0.23,"TGA":0.3,"GCA":0.29,"GCC":0.22,"GCG":0.11,"GCT":0.38,"TGC":0.37,"TGT":0.63,"GAC":0.35,"GAT":0.65,"GAA":0.7,"GAG":0.3,"TTC":0.41,"TTT":0.59,"GGA":0.22,"GGC":0.19,"GGG":0.12,"GGT":0.47,"CAC":0.36,"CAT":0.64,"ATA":0.27,"ATC":0.26,"ATT":0.46,"AAA":0.58,"AAG":0.42,"CTA":0.14,"CTC":0.06,"CTG":0.11,"CTT":0.13,"TTA":0.28,"TTG":0.29,"ATG":1,"AAC":0.41,"AAT":0.59,"CCA":0.42,"CCC":0.15,"CCG":0.12,"CCT":0.31,"CAA":0.69,"CAG":0.31,"AGA":0.48,"AGG":0.21,"CGA":0.07,"CGC":0.06,"CGG":0.04,"CGT":0.14,"AGC":0.11,"AGT":0.16,"TCA":0.21,"TCC":0.16,"TCG":0.1,"TCT":0.26,"ACA":0.3,"ACC":0.22,"ACG":0.14,"ACT":0.35,"GTA":0.21,"GTC":0.21,"GTG":0.19,"GTT":0.39,"TGG":1,"TAC":0.44,"TAT":0.56},"src":"Kaynak: Kazusa CUTG (Nakamura 2000) türevi."},
"d_melanogaster":{"n":"Drosophila melanogaster","c":"sirkesineği","tax":7227,"t":{"TAA":0.41,"TAG":0.33,"TGA":0.25,"GCA":0.17,"GCC":0.45,"GCG":0.19,"GCT":0.19,"TGC":0.71,"TGT":0.29,"GAC":0.47,"GAT":0.53,"GAA":0.33,"GAG":0.67,"TTC":0.62,"TTT":0.38,"GGA":0.29,"GGC":0.43,"GGG":0.07,"GGT":0.21,"CAC":0.6,"CAT":0.4,"ATA":0.19,"ATC":0.47,"ATT":0.34,"AAA":0.3,"AAG":0.7,"CTA":0.09,"CTC":0.15,"CTG":0.43,"CTT":0.1,"TTA":0.05,"TTG":0.18,"ATG":1,"AAC":0.56,"AAT":0.44,"CCA":0.25,"CCC":0.33,"CCG":0.29,"CCT":0.13,"CAA":0.3,"CAG":0.7,"AGA":0.09,"AGG":0.11,"CGA":0.15,"CGC":0.33,"CGG":0.15,"CGT":0.16,"AGC":0.25,"AGT":0.14,"TCA":0.09,"TCC":0.24,"TCG":0.2,"TCT":0.08,"ACA":0.2,"ACC":0.38,"ACG":0.26,"ACT":0.17,"GTA":0.11,"GTC":0.24,"GTG":0.47,"GTT":0.19,"TGG":1,"TAC":0.63,"TAT":0.37},"src":"Kaynak: Kazusa CUTG (Nakamura 2000) türevi."},
"c_elegans":{"n":"Caenorhabditis elegans","c":"C. elegans","tax":6239,"t":{"TAA":0.43,"TAG":0.18,"TGA":0.39,"GCA":0.31,"GCC":0.2,"GCG":0.13,"GCT":0.36,"TGC":0.45,"TGT":0.55,"GAC":0.32,"GAT":0.68,"GAA":0.62,"GAG":0.38,"TTC":0.51,"TTT":0.49,"GGA":0.59,"GGC":0.12,"GGG":0.08,"GGT":0.2,"CAC":0.39,"CAT":0.61,"ATA":0.16,"ATC":0.31,"ATT":0.53,"AAA":0.59,"AAG":0.41,"CTA":0.09,"CTC":0.17,"CTG":0.14,"CTT":0.25,"TTA":0.11,"TTG":0.23,"ATG":1,"AAC":0.38,"AAT":0.62,"CCA":0.53,"CCC":0.09,"CCG":0.2,"CCT":0.18,"CAA":0.66,"CAG":0.34,"AGA":0.29,"AGG":0.08,"CGA":0.23,"CGC":0.1,"CGG":0.09,"CGT":0.21,"AGC":0.1,"AGT":0.15,"TCA":0.26,"TCC":0.13,"TCG":0.15,"TCT":0.21,"ACA":0.34,"ACC":0.18,"ACG":0.15,"ACT":0.32,"GTA":0.16,"GTC":0.22,"GTG":0.23,"GTT":0.39,"TGG":1,"TAC":0.44,"TAT":0.56},"src":"Kaynak: Kazusa CUTG (Nakamura 2000) türevi."},
"g_gallus":{"n":"Gallus gallus","c":"tavuk","tax":9031,"t":{"TAA":0.32,"TAG":0.2,"TGA":0.47,"GCA":0.26,"GCC":0.32,"GCG":0.13,"GCT":0.29,"TGC":0.6,"TGT":0.4,"GAC":0.5,"GAT":0.5,"GAA":0.43,"GAG":0.57,"TTC":0.55,"TTT":0.45,"GGA":0.27,"GGC":0.31,"GGG":0.25,"GGT":0.18,"CAC":0.6,"CAT":0.4,"ATA":0.18,"ATC":0.46,"ATT":0.35,"AAA":0.44,"AAG":0.56,"CTA":0.06,"CTC":0.18,"CTG":0.41,"CTT":0.13,"TTA":0.08,"TTG":0.13,"ATG":1,"AAC":0.57,"AAT":0.43,"CCA":0.28,"CCC":0.3,"CCG":0.14,"CCT":0.27,"CAA":0.27,"CAG":0.73,"AGA":0.22,"AGG":0.21,"CGA":0.1,"CGC":0.19,"CGG":0.18,"CGT":0.1,"AGC":0.26,"AGT":0.14,"TCA":0.15,"TCC":0.2,"TCG":0.07,"TCT":0.18,"ACA":0.3,"ACC":0.31,"ACG":0.14,"ACT":0.25,"GTA":0.12,"GTC":0.22,"GTG":0.45,"GTT":0.21,"TGG":1,"TAC":0.6,"TAT":0.4},"src":"Kaynak: Kazusa CUTG (Nakamura 2000) türevi."},
"b_subtilis":{"n":"Bacillus subtilis","c":"B. subtilis","tax":1423,"t":{"TAA":0.61,"TAG":0.15,"TGA":0.24,"GCA":0.28,"GCC":0.22,"GCG":0.26,"GCT":0.24,"TGC":0.54,"TGT":0.46,"GAC":0.36,"GAT":0.64,"GAA":0.68,"GAG":0.32,"TTC":0.32,"TTT":0.68,"GGA":0.31,"GGC":0.34,"GGG":0.16,"GGT":0.19,"CAC":0.32,"CAT":0.68,"ATA":0.13,"ATC":0.37,"ATT":0.49,"AAA":0.7,"AAG":0.3,"CTA":0.05,"CTC":0.11,"CTG":0.24,"CTT":0.23,"TTA":0.21,"TTG":0.16,"ATG":1,"AAC":0.44,"AAT":0.56,"CCA":0.19,"CCC":0.09,"CCG":0.44,"CCT":0.28,"CAA":0.52,"CAG":0.48,"AGA":0.25,"AGG":0.1,"CGA":0.1,"CGC":0.2,"CGG":0.17,"CGT":0.18,"AGC":0.23,"AGT":0.11,"TCA":0.23,"TCC":0.13,"TCG":0.1,"TCT":0.2,"ACA":0.4,"ACC":0.17,"ACG":0.27,"ACT":0.16,"GTA":0.2,"GTC":0.26,"GTG":0.26,"GTT":0.28,"TGG":1,"TAC":0.35,"TAT":0.65},"src":"Kaynak: Kazusa CUTG (Nakamura 2000) türevi."}
};
var ORG = 'h_sapiens';
try{ var _o=localStorage.getItem('plazmit:org'); if(_o)ORG=_o; }catch(e){}
try{ var _c=localStorage.getItem('plazmit:cut'); if(_c){ var ex=JSON.parse(_c);
     for(var k in ex) if(ex.hasOwnProperty(k)) CUT[k]=ex[k]; } }catch(e){}
if(!CUT[ORG]) ORG='h_sapiens';

var AANAME={A:'Ala',R:'Arg',N:'Asn',D:'Asp',C:'Cys',Q:'Gln',E:'Glu',G:'Gly',H:'His',
 I:'Ile',L:'Leu',K:'Lys',M:'Met',F:'Phe',P:'Pro',S:'Ser',T:'Thr',W:'Trp',Y:'Tyr',V:'Val','*':'Stop'};
var AAORDER='ARNDCQEGHILKMFPSTWYV*'.split('');

/* ---- TissueCoCoPUTs (52 GTEx dokusu) ve CancerCoCoPUTs (TCGA tümör tipleri) ----
   Her satır: ad|64 kodon, her biri 2 karakterlik base64 (aminoasit içi ‰).
   Kodon sırası CUTX_ORD'da. İlk kullanımda çözülür.                              */
var CUTX_ORD="TTT,TTC,TTA,TTG,CTT,CTC,CTA,CTG,ATT,ATC,ATA,ATG,GTT,GTC,GTA,GTG,TAT,TAC,TAA,TAG,CAT,CAC,CAA,CAG,AAT,AAC,AAA,AAG,GAT,GAC,GAA,GAG,TCT,TCC,TCA,TCG,CCT,CCC,CCA,CCG,ACT,ACC,ACA,ACG,GCT,GCC,GCA,GCG,TGT,TGC,TGA,TGG,CGT,CGC,CGA,CGG,AGT,AGC,AGA,AGG,GGT,GGC,GGA,GGG".split(',');
var CUTX_A="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
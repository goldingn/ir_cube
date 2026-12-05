import os, csv
OUT = os.path.join(os.environ.get('HUT_DIR', 'analysis/hut_model'), 'feeding/extract') + '/'   # run from the repository root, or set HUT_DIR
COLS="arm_id,trial,paper_id,location,species,n_collected,n_v7_match,hut_nights,nights_flag,entry_pct_printed,deterrence_pct_printed,fed_alive,fed_dead,fed_total,fed_denominator,fed_pct_printed,fed_flag,fed_includes_dead,bfi_pct_printed,pp_pct_printed,exited,exit_denominator,exit_pct_printed,exit_flag,exit_definition,d24_printed,d72_printed,mort_consistency,quote_fed,quote_entry,quote_exit,notes".split(',')
rows=[]
def add(**k):
    r={c:'NA' for c in COLS}
    for a,b in k.items():
        assert a in COLS, a
        r[a]=b
    rows.append(r)

# ---------------- adeogun2012 ----------------
ad=dict(trial='pbo_adeogun2012_NewBussa',paper_id='adeogun2012',location='Table 2 p37',
  species='An. gambiae s.s. (Table 2 title; Results text says the 2306 females were An. gambiae s.l., 62.2% s.s.)',
  hut_nights='72',nights_flag='derived_design',fed_flag='count',fed_includes_dead='unclear',exit_flag='count',
  exit_definition="'Total females in traps' = veranda and exit traps ('proportion of A. gambiae ... in the veranda and exit traps')",
  d72_printed='NA')
adn='72 hut-nights per arm: 12-week Latin square, 6 arms rotated weekly among 6 huts, 432 hut-nights (72 nights x 6 huts) printed; printed females/night 6.5 = 470/72. Holding time and whether dead mosquitoes were scored fed are not described. Churcher Data 2 (trial 61) has the same N_total/N_fed/N_exited/dead but Nights_collect 36.'
add(arm_id='U42',n_collected='470',n_v7_match='yes',deterrence_pct_printed='NA',fed_total='270',fed_denominator='470',fed_pct_printed='57.5',
    bfi_pct_printed='NA',pp_pct_printed='NA',exited='110',exit_denominator='470',exit_pct_printed='23.4',d24_printed='20',mort_consistency='ok',
    quote_fed='Total females blood fed 270; % blood fed 57.5',quote_entry='Total females Caught 470; Females caught Per night 6.5',
    quote_exit='Total females in traps* 110; % exophily 23.4',notes='Untreated net. '+adn,**ad)
add(arm_id='Q1',n_collected='344',n_v7_match='yes',deterrence_pct_printed='26.8',fed_total='10',fed_denominator='344',fed_pct_printed='2.9',
    bfi_pct_printed='94.9',pp_pct_printed='96.2',exited='142',exit_denominator='344',exit_pct_printed='41.3',d24_printed='252',mort_consistency='ok',
    quote_fed='PermaNet 3.0 (unwashed): Total females blood fed 10; % blood fed 2.9; % BFI 94.9; % personal protection 96.2',
    quote_entry='Total females Caught 344; % deterrence 26.8',quote_exit='Total females in traps* 142; % exophily 41.3',
    notes='PermaNet 3.0 unwashed. '+adn,**ad)
add(arm_id='B1',n_collected='368',n_v7_match='yes',deterrence_pct_printed='21.7',fed_total='47',fed_denominator='368',fed_pct_printed='12.8',
    bfi_pct_printed='77.7',pp_pct_printed='82.6',exited='162',exit_denominator='368',exit_pct_printed='44.0',d24_printed='144',mort_consistency='ok',
    quote_fed='Olyset (unwashed): Total females blood fed 47; % blood fed 12.8; % BFI 77.7; % personal protection 82.6',
    quote_entry='Total females Caught 368; % deterrence 21.7',quote_exit='Total females in traps* 162; % exophily 44.0',
    notes='Olyset Net unwashed. '+adn,**ad)

# ---------------- allossogbe2017 ----------------
al=dict(trial='pbo_allossogbe2017_cove',paper_id='allossogbe2017',location='Tables 1-4 p10-11',species='An. gambiae s.l.',
  hut_nights='36',nights_flag='derived_design',fed_flag='count',fed_includes_dead='yes',exit_flag='count',
  exit_definition="veranda trap: 'Exophily rate = (N veranda) x 100 / N Hut'; Table 1/2 split Total = Hut + Veranda",
  d24_printed='NA',d72_printed='NA')
aln=("Nights not printed: 36 = 6 arms in 6 huts with nets rotated after each six-day period by Latin square (one full square; Churcher Data 2 also 36). "
     "Fed: 'grouped according to their physiological status (dead or alive, fed or unfed)'; BFR = N fed / total N collected. "
     "Text says control blood-feeding rate '3.06%', which contradicts Table 3 (54/243 = 22.2%); Table 3 counts used. "
     "Table 2 'Proportion (%)' is induced exophily relative to control, not veranda/total, so exit_pct_printed left NA. "
     "Churcher Data 2 (trial 3) N_fed and N_exited equal these counts.")
mc_al="ok: no counts printed; Table 4 gives only control-corrected (Abbott) % mortality; data_v7 d24/n with control 14/243 reproduces the printed corrected % ({}%)"
add(arm_id='U43',n_collected='243',n_v7_match='yes',fed_total='54',fed_denominator='243',fed_pct_printed='NA',exited='121',exit_denominator='243',
    mort_consistency="not checkable: Table 4 prints '-' for the control; data_v7 d24 14 not in paper (consistent with the corrected % of all five LLIN arms)",
    quote_fed='Untreated control Total 243 Fed 54',quote_entry='Untreated control Total 243 Hut 122 Veranda 121',quote_exit='Untreated control Total 243 Hut 122 Veranda 121',
    notes='Untreated net. '+aln,**al)
for aid,prod,n,det,fed,bfi,hut,ver,prop,corr in [
    ('Q10','PermaNet 3.0','224','7.82','24','51.79','24','200','78.66','24.68'),
    ('B7','PermaNet 2.0','249','-2.47','36','34.24','94','155','24.81','10.93'),
    ('B46','LifeNet','362','-48.97','88','NA','156','206','NS','3.56'),
    ('Q9','Olyset Plus','317','-30.45','27','61.67','82','235','48.48','8.62'),
    ('B6','Olyset Net','371','-52.67','67','NA','118','253','36.65','6.76')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed='NA',
        bfi_pct_printed=bfi,exited=ver,exit_denominator=n,mort_consistency=mc_al.format(corr),
        quote_fed=f'{prod} Total {n} Fed {fed} Inhibition rate (%) {bfi if bfi!="NA" else "NS"}',
        quote_entry=f'{prod} Total {n} ... Proportion (%) {det}',
        quote_exit=f'{prod} Total {n} Hut {hut} Veranda {ver} Proportion (%) {prop}',
        notes=f'{prod} unwashed. Printed Table 2 induced-exophily proportion {prop}. '+('BFI printed as NS. ' if bfi=='NA' else '')+aln,**al)

# ---------------- alou2026 ----------------
for site,trial,loc_s,sp,hn,arms in [
  ('Mbe','pbo_alou2026_Mbe','a','An. gambiae s.l. (83.1% of all mosquitoes collected at M\'Be were An. gambiae s.l.; tables give Anopheles females)','132',
   [('B8','Olyset','1451','663','45.9','109'),('Q11','Olyset Plus','1090','183','16.1','199'),('Q12','PermaNet 3.0','1049','300','27.5','217'),
    ('Q13','Tsara Boost','707','206','27','162'),('Q14','Veeralin','1211','411','30.6','243')]),
  ('Lupiro','pbo_alou2026_Lupiro','b','An. arabiensis (99.9% by PCR)','72',
   [('B47','Olyset','1514','65','5.1','598'),('Q59','Olyset Plus','1489','31','3.5','719'),('Q60','PermaNet 3.0','1170','32','4.7','737'),
    ('Q61','Tsara Boost','869','48','5.3','443'),('Q62','Veeralin','1710','91','6.5','1031')])]:
    for aid,prod,n,fed,pct,dead in arms:
        add(arm_id=aid,trial=trial,paper_id='alou2026',location=f'Supplementary Table S6{loc_s} (fed), S4{loc_s} (N, dead), alou2026_supp.pdf',species=sp,
            n_collected=n,n_v7_match='yes',hut_nights=hn,nights_flag='printed',fed_total=fed,fed_denominator=n,fed_pct_printed=pct,fed_flag='count',
            fed_includes_dead='yes',exit_flag='not_reported',
            exit_definition="exit traps present ('collected on hut floors, within the nets and in exit traps'; M'Be huts have a single verandah exit-trap) but exiting not reported",
            d24_printed=dead,mort_consistency='ok',
            quote_fed=f'Unwashed {prod} N {n} n fed {fed} % fed {pct}',quote_entry='NA',quote_exit='NA',
            notes=(f'{prod} unwashed, {site}. Printed hut-nights: '+("'n = 132 observations per arm' (11 West African huts, Latin square, 22 weeks)" if site=='Mbe' else "'n = 72 observations per arm' (24 Ifakara huts in 4 blocks, 6x6 Williams design, 36 nights, two huts per arm per night)")+
                   f'. Printed % fed is a GLMM estimate, not n fed/N ({int(fed)/int(n)*100:.1f}% raw). Dead and alive scored fed/unfed; N = mosquitoes collected. No deterrence, entry, BFI or exiting printed. '
                   'Untreated (Safi Net) control is not a data_v7 arm; its feeding is shown only in Fig 3 (digitised approx. '+('52%' if site=='Mbe' else '23%')+', no counts).'))

# ---------------- bayili2019 ----------------
by=dict(trial='bayili2019_VK_2016',paper_id='bayili2019',location='S1 File pone.0226191.s001.xlsx (total rows); Table 3 p7 (% fed, BFI); Table 4 p7 (n, deterrence, exiting)',
  species='An. gambiae s.l. (Churcher Data 2 lists An. coluzzii)',hut_nights='63',nights_flag='derived_design',fed_flag='count',fed_includes_dead='yes',exit_flag='count',
  exit_definition="verandah trap: 'induced exophily, i.e. the proportion of mosquitoes collected in the verandah trap relative to the total number collected in the hut'",
  d72_printed='NA',mort_consistency='ok')
byn=("63 hut-nights per arm: 63 consecutive nights, 7 arms rotated weekly among 7 huts (7 sleepers), one hut per arm per night. "
     "S1 total row splits collected into inside net / in hut / veranda; fed and dead scored on all collected (dead and alive), fed rate = Nb blood fed / total caught. "
     "PP formula given but per-arm PP not printed.")
for aid,prod,n,ins,inh,ver,ex,det,fed,fpct,bfi,dead,q in [
    ('U33','Untreated control','1848','565','741','542','29.32','NA','1190','64.4','NA','207','Untreated net'),
    ('P53','DawaPlus 2.0 unwashed','1548','366','557','625','40.37','16.23','933','60.3','6.4','232','DawaPlus 2.0 0W'),
    ('Q15','DawaPlus 3.0 unwashed','1365','124','547','694','50.84','26.13','586','42.93','33.3','296','DawaPlus 3.0 0W'),
    ('Q16','DawaPlus 4.0 unwashed','846','35','221','590','69.73','54.22','286','33.8','47.5','365','DawaPlus 4.0 0W')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,bfi_pct_printed=bfi,
        exited=ver,exit_denominator=n,exit_pct_printed=ex,d24_printed=dead,
        quote_fed=f'S1 total row {q}: total caught {n}, Nb blood fed {fed}; Table 3 blood-feeding rate {fpct}%'+('' if bfi=='NA' else f', BFI {bfi}%'),
        quote_entry=f'Table 4: number of mosquitoes caught {n}; deterrence {det if det!="NA" else "-"}',
        quote_exit=f'S1: inside net {ins}, in hut {inh}, veranda {ver}; Table 4 exiting rate {ex}%',
        notes=f'{prod}. '+byn+(' Churcher Data 2 (trial 42) control N_total 1848, N_fed 1190 match.' if aid=='U33' else ''),**by)

# ---------------- hughes2020 ----------------
for aid,trial,yr,prod,n,nv7,hn,det,fpct,fed,bfi,pp,epct,ex,mpct,dead in [
    ('U34','hughes2020_Tengrela_2016wild','2016','Untreated net','206','203','10','NA','54.85','113','NA','NA','27.18','56','4.93','10'),
    ('P54','hughes2020_Tengrela_2016wild','2016','PermaNet 2.0','169','167','10','17.96','46.15','78','15.86','30.97','28.40','48','8.38','14'),
    ('U35','hughes2020_Tengrela_2017wild','2017','Untreated net','194','189','24','NA','69.07','134','NA','NA','15.46','30','5.29','10'),
    ('P55','hughes2020_Tengrela_2017wild','2017','PermaNet 2.0','144','140','24','25.77','52.78','76','23.59','43.28','16.67','24','13.57','19')]:
    add(arm_id=aid,trial=trial,paper_id='hughes2020',location='Additional file 1 Table S7 (outcomes), Table S1 (hut-nights), Table S6',
        species='An. gambiae s.l. (Tengrela: 87.4% An. coluzzii)',n_collected=n,
        n_v7_match=f'no: data_v7 n {nv7} = mortality denominator, which excludes mosquitoes that escaped during the 24 h holding (Methods); printed % mortality {mpct} = {dead}/{nv7}',
        hut_nights=hn,nights_flag='printed',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,fed_flag='derived_pct',
        fed_includes_dead='yes',bfi_pct_printed=bfi,pp_pct_printed=pp,exited=ex,exit_denominator=n,exit_pct_printed=epct,exit_flag='derived_pct',
        exit_definition="'Exophily: mosquitoes found in veranda as a proportion of the total number collected in the hut'",
        d24_printed='NA',d72_printed='NA',mort_consistency=f'ok: only % printed ({mpct}%), equals data_v7 {dead}/{nv7}',
        quote_fed=f'% blood-fed {fpct}'+('' if bfi=='NA' else f'; % feeding inhibition {bfi}; % personal protection {pp}'),
        quote_entry=f'Total An. gambaie s.l collected {n}; % deterrence {det if det!="NA" else "-"}',
        quote_exit=f'% exophily {epct}',
        notes=(f'{prod}, wild-entry trial {yr}. Counts derived from printed % x total collected ({n}); the derived counts reproduce the printed % exactly'
               +(f' and the printed PP ({pp}%) ' if pp!='NA' else ' ')+
               f'. Hut-nights from Table S1 ({"one hut per arm x 10 nights (huts 5, 6)" if yr=="2016" else "two huts per arm x 12 nights"}); Table S6 prints females per night per hut. '
               'Mosquitoes scored dead/alive and for abdominal status (unfed, partially-fed, blood-fed, semi-gravid/gravid); whether partially fed counts as blood-fed is not stated. '
               'Reared-release trial (Trial A) arms not used.'))

# ---------------- kweka2019 + tungu2021veeralin ----------------
kw=dict(trial='kweka2019_MAGNet',paper_id='kweka2019',location='Table 1 p4 (and Table 3 p5 for deaths)',species='An. funestus (wild, Zeneti, Muheza)',
  hut_nights='36',nights_flag='derived_design',fed_flag='count',fed_includes_dead='yes',exit_flag='count',
  exit_definition="'Total females in verandah and exit traps'",d72_printed='NA',mort_consistency='ok')
kwn=("36 hut-nights per arm: 6 arms rotated through 6 East African veranda-trap huts by Latin square, 'Data were collected for 36 nights' (one hut per arm per night). "
     "Mosquitoes 'scored as dead or alive and as fed or unfed'.")
for aid,prod,n,det,ex,epct,fed,fpct,bfi,pp,dead,extra in [
    ('U40','Untreated net','182','NA','72','39.6','36','19.8','NA','NA','12',''),
    ('P56','MAGNet unwashed','202','0','144','71.3','45','22.3','0.0','0','12',' Printed deterrence, BFI and PP are 0 where the treated arm had more entry/feeding than control (negative values truncated).'),
    ('P57','DuraNet unwashed','288','0','220','76.4','34','11.8','40.4','5.5','12',' Deterrence printed 0 although 288 > 182 (negative truncated). The same DuraNet unwashed arm is printed identically in Tungu 2021 Table 3/4 (288 caught, 220 exited, 34 fed, 12 dead), which is why data_v7 joins the two papers into one trial.'),
    ('P58','Interceptor unwashed','171','6','105','61.4','43','25.1','0','0a','14',' BFI and PP printed 0 (more feeding than control).')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,bfi_pct_printed=bfi,
        pp_pct_printed=pp.replace('a',''),exited=ex,exit_denominator=n,exit_pct_printed=epct,d24_printed=dead,
        quote_fed=f'{prod}: Total females blood fed {fed}; % blood fed {fpct}'+('' if bfi=='NA' else f'; % BFI {bfi}; % personal protection {pp}'),
        quote_entry=f'Total females caught {n}; % deterrence {det if det!="NA" else "-"}',
        quote_exit=f'Total females in verandah and exit traps {ex}; % exophily {epct}',
        notes=prod+'. '+kwn+extra,**kw)
tu=dict(trial='kweka2019_MAGNet',paper_id='tungu2021veeralin',location='Table 3 p4 (entry, exit, fed); Table 4 p4 (deaths)',species='An. funestus s.l. (wild, Zeneti, Muheza)',
  hut_nights='36',nights_flag='derived_design',fed_flag='count',fed_includes_dead='unclear',exit_flag='count',
  exit_definition="'Total no. of females in verandah and exit traps' (exit traps = window and eave traps)",d72_printed='NA',mort_consistency='ok')
tun=("36 hut-nights per arm: 6 arms, 6 huts, treatments rotated every 6 nights by Latin square, 6 rounds over 6 weeks (one hut per arm per night). "
     "Paper does not say whether dead mosquitoes were scored fed; % blood-fed = fed / total caught. "
     "Tungu 2021 is a separate trial (own untreated arm) that data_v7 merges with Kweka 2019 under kweka2019_MAGNet via the shared DuraNet arm (P57).")
for aid,prod,n,det,ex,epct,fed,fpct,bfi,pp,dead in [
    ('U41','Untreated net','374','NA','134','35.8','111','29.7','NA','NA','10'),
    ('Q54','PermaNet 3.0 unwashed','256','31.5','179','70','52','20.3','31.6','53.2','64'),
    ('Q55','Veeralin unwashed','319','14.7','223','69.9','49','15.4','48.1','55.6','46')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,bfi_pct_printed=bfi,
        pp_pct_printed=pp,exited=ex,exit_denominator=n,exit_pct_printed=epct,d24_printed=dead,
        quote_fed=f'{prod}: Total no. of blood-fed females {fed}; % Blood-fed {fpct}'+('' if bfi=='NA' else f'; % BFI {bfi}; % Personal protection {pp}'),
        quote_entry=f'Total no. of females caught {n}; % Deterrence {det if det!="NA" else "-"}',
        quote_exit=f'Total no. of females in verandah and exit traps {ex}; % Exophily {epct}',
        notes=prod+'. '+tun+(' Tungu 2021 prints DuraNet deterrence 0 vs this control (288 < 374 would give 23%), consistent with that row being copied from Kweka 2019.' if aid=='U41' else ''),**tu)

# ---------------- mahande2018 ----------------
mh=dict(trial='pbo_mahande2018_magugu_2015',paper_id='mahande2018',location='Table 1 p6',species='An. arabiensis',hut_nights='25',nights_flag='derived_design',
  fed_flag='count',fed_includes_dead='yes',exit_flag='count',exit_definition="'Number females in exit traps and verandah' (window traps and verandah traps)",
  d72_printed='NA',mort_consistency='ok')
mhn=("Hut-nights 25 per arm = printed total / printed 'Females caught/night' for every arm (385/15.4, 84/3.4, 257/10.3, 241/9.6, 169/6.8); "
     "the design text (5 arms in 5 huts, weekly Latin-square rotation, '6 weeks') does not give the night count and Churcher Data 2 lists 30. "
     "Mosquitoes 'sorted into their live status and abdominal conditions'. Printed 'Blood feeding inhibition (%)' equals PP = 100 x (Bu - Bt)/Bu on counts, not the reduction in % fed. "
     "d24 = 'Total number dead females (K)' = immediate + delayed (24 h). Churcher Data 2 (trial 18) N_fed and N_exited match.")
for aid,prod,n,det,ex,epct,fed,fpct,bfi,pp,dead,imm,dl in [
    ('U45','Untreated net (u)','385','0','118','30.6','176','45.7','0','NA','1','0','1'),
    ('B16','DuraNet unwashed','84','78.18','73','86.9','3','3.6','98.3','98.3','10','4','6'),
    ('Q24','PermaNet 3.0 unwashed','241','37.40','188','78.0','31','12.9','82.4','82.4','10','6','4')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,bfi_pct_printed=bfi,
        pp_pct_printed=pp,exited=ex,exit_denominator=n,exit_pct_printed=epct,d24_printed=dead,
        quote_fed=f'Number of blood-fed females (B) {fed}; Percentage of blood-fed {fpct}; Blood feeding inhibition (%) {bfi}'+('' if pp=='NA' else f'; Personal protection (%) {pp}'),
        quote_entry=f'Total number of females caught {n}; Deterrence (%) {det}',
        quote_exit=f'Number females in exit traps and verandah {ex}; Exophily (%) {epct}',
        notes=f'{prod}. Dead: immediate {imm} + delayed {dl}. '+mhn,**mh)

# ---------------- menze2020 ----------------
mz=dict(trial='pbo_menze2020_mibellon_2016',paper_id='menze2020',location='Table 2 p7',species='An. funestus s.s.',hut_nights='60',nights_flag='derived_design',
  fed_flag='derived_pct',fed_includes_dead='yes',exit_flag='derived_pct',
  exit_definition="'Exophily (%) = 100 x (Ev/Et) where Ev is the total number of mosquitoes found in veranda and Et is the total number of both inside the hut and veranda'",
  d24_printed='NA',d72_printed='NA')
mzn=("Only % printed; counts = round(% x Females caught). 60 hut-nights per arm: 'carried out during 60 night', nets rotated by Latin square, one hut per arm per night "
     "(text also says '10 weeks corresponding to 360 man-nights', i.e. 6 sleepers/huts x 60, while 5 arms and 5 huts are analysed). "
     "Samples 'classified as dead, alive, blood fed or unfed'; BFR = N fed / total N collected. Printed PP = 100 x (Bu - Bt)/Bu with Bu = 159.")
for aid,prod,n,ent,det,epct,fpct,bfi,pp,mpct,dead,extra in [
    ('U46','Control','390','33.7','0.0','6.9','40.8','0.0','0.0','5.4','21',''),
    ('B23','Olyset','176','15.2','54.9','29.0','15.3','62.37','83.01','9.7','17',''),
    ('B24','PermaNet 2.0','237','20.5','39.2','17.7','19.8','51.36','70.44','12.2','29',''),
    ('Q31','Olyset Plus','199','13.6','49.0','22.1','17.2','55.63','77.35','25.1','50',' Printed PP 77.35 implies 36 fed (100 x (159-36)/159), not the 34 derived from 17.2% x 199; the printed % is used.'),
    ('Q32','PermaNet 3.0','153','13.2','60.8','17.0','15.7','61.52','84.90','30.1','46','')]:
    fed=str(round(float(fpct)*int(n)/100)); ex=str(round(float(epct)*int(n)/100))
    add(arm_id=aid,n_collected=n,n_v7_match='yes',entry_pct_printed=ent,deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed=fpct,
        bfi_pct_printed=bfi,pp_pct_printed=pp,exited=ex,exit_denominator=n,exit_pct_printed=epct,
        mort_consistency=f'ok: only % printed (overall mortality {mpct}%); round({mpct} x {n}/100) = {dead} = data_v7 d24',
        quote_fed=f'{prod}: Blood fed (%) {fpct}; Blood feed inh. (%) {bfi}; Personal protection (%) {pp}',
        quote_entry=f'Females caught {n}; entry rate {ent}; Deterrence (%) {det}',quote_exit=f'Exophily% {epct}',
        notes=f'{prod} (unwashed). '+mzn+extra,**mz)

# ---------------- oumbouke2019b ----------------
ou=dict(trial='oumbouke2019b_Mbe_2014',paper_id='oumbouke2019b',location='Table 1 p5',species='An. gambiae s.s.',hut_nights='30',nights_flag='printed',
  fed_flag='count',fed_includes_dead='yes',exit_flag='count',exit_definition="'Total no. of females in veranda' (veranda trap on the fourth side)",
  d24_printed='NA',d72_printed='NA')
oun=("Hut-nights: 'The hut trial spanned 5 weeks ... corresponding to 30 nights of collection per hut', 5 arms in 5 huts (one hut per arm per night); "
     "but the printed 'Mean no. caught/night' (29.2, 14.0, 10.2) equals total/36 for every arm. Physiological status (live, dead, unfed, blood-fed, semi-gravid, gravid) recorded for all collected. "
     "% blood-fed shown only in Fig 1 (bars, not digitised since counts are printed). Mortality only in Fig 2 and text.")
for aid,prod,n,det,ex,epct,fed,bfi,pp,mc in [
    ('U38','Untreated net','1054','NA','248','23.5','665','NA','NA','not checkable from print: control mortality only in Fig 2; data_v7 d24 23 is consistent with the printed overall insecticidal effect of both LLINs (e.g. (147-23)/1054 = 11.8%)'),
    ('P52','MAGNet LN 0w','506','52.0','279','55.1','206','35.5','69.0','ok: text prints 29% mortality for unwashed MAGNet; data_v7 147/506 = 29.1%; OIE (147-23)/1054 = 11.8% as printed'),
    ('Q42','VEERALIN LN 0w','366','65.3','203','55.5','86','62.7','87.1','ok: text prints 51% for unwashed VEERALIN; data_v7 186/366 = 50.8%; OIE (186-23)/1054 = 15.5% as printed')]:
    add(arm_id=aid,n_collected=n,n_v7_match='yes',deterrence_pct_printed=det,fed_total=fed,fed_denominator=n,fed_pct_printed='NA',bfi_pct_printed=bfi,
        pp_pct_printed=pp,exited=ex,exit_denominator=n,exit_pct_printed=epct,mort_consistency=mc,
        quote_fed=f'{prod}: Total no. of blood-fed females {fed}'+('' if bfi=='NA' else f'; % Blood-feeding inhibition {bfi}; % Personal protection {pp}'),
        quote_entry=f'Total no. of females caught {n}; % Deterrence {det if det!="NA" else "-"}',
        quote_exit=f'Total no. of females in veranda {ex}; % Exiting {epct}',notes=prod+'. '+oun,**ou)

# ---------------- whopes2012 ----------------
wh=dict(trial='pbo_whopes2012olysetplus_Muheza_2012',paper_id='whopes2012',location='Table 4 (PDF p32, fed %), Table 5 (PDF p33, mortality %), text p17-18',
  species='An. gambiae s.s. (Table 4: "68 An. gambiae"; text: An. gambiae s.s., pyrethroid susceptible)',hut_nights='72',nights_flag='derived_design',
  fed_flag='derived_pct',fed_includes_dead='unclear',exit_flag='not_reported',exit_definition="induced exophily defined ('exiting and caught in the veranda trap') but not reported for Muheza",
  d24_printed='NA',d72_printed='NA')
whn=("WHOPES working-group summary of Tungu et al. 2012b (unpublished report). 72 hut-nights per arm: weekly rotation, 'Six nets were used per treatment arm; each was tested one night during the week', "
     "'12 weeks were necessary to complete two Latin square designs' (6 x 12; Churcher Data 2 also 72). Only % fed printed; whether dead mosquitoes were scored fed is not stated. "
     "Text swaps unwashed Olyset Plus/Olyset Net mortality ('100% and 98% respectively') relative to Table 5 (98 and 100).")
add(arm_id='U48',n_collected='68',n_v7_match='yes',fed_total='49',fed_denominator='68',fed_pct_printed='72',mort_consistency='ok: only % printed (9); 6/68 = 8.8%',
    quote_fed='Muheza ... (68 An. gambiae): Untreated net 72',quote_entry='(68 An. gambiae) [number of mosquitoes collected in the control hut]',
    quote_exit='NA',notes='Untreated net. Fed = round(72 x 68/100) = 49. Compilation (Churcher Data 2 trial 55): N_fed = 49, N_exited = 32. '+whn,**wh)
add(arm_id='B43',n_collected='NA',n_v7_match='no: report prints no per-arm total for treated arms; data_v7 n 13 = Churcher Data 2 N_total (Tungu PK 2012)',
    deterrence_pct_printed='81',fed_total='0',fed_denominator='13',fed_pct_printed='0',bfi_pct_printed='100',
    mort_consistency='ok: only % printed (100); 13/13',
    quote_fed='Olyset Net unwashed: 0 (blood-feeding %), 100 (BFI)',quote_entry="'only the unwashed Olyset Net gave significant deterrence (81%) against An. gambiae s.s.'",
    quote_exit='NA',notes='Olyset Net unwashed. Denominator for derived fed count = data_v7 n 13 (not printed). Deterrence 81% = (68-13)/68. Compilation: N_fed = 0, N_exited = 4. '+whn,**wh)
add(arm_id='Q56',n_collected='NA',n_v7_match='no: report prints no per-arm total for treated arms; data_v7 n 44 = Churcher Data 2 N_total (Tungu PK 2012)',
    fed_total='4',fed_denominator='44',fed_pct_printed='9',bfi_pct_printed='88',mort_consistency='ok: only % printed (98); 43/44 = 97.7%',
    quote_fed='Olyset Plus unwashed: 9 (blood-feeding %), 88 (BFI)',quote_entry='NA',quote_exit='NA',
    notes='Olyset Plus unwashed. Fed = round(9 x 44/100) = 4, denominator = data_v7 n (not printed). Deterrence not printed (text: only Olyset Net deterred significantly). Compilation: N_fed = 4, N_exited = 38. '+whn,**wh)

# ---------------- yewhalaw2022 ----------------
yw=dict(trial='pbo_yewhalaw2022_asendabo_2020',paper_id='yewhalaw2022',location='Fig 3 (fed), Fig 4 (n bar labels, verandah), Results p5-7',
  species='Anopheles spp. (97% An. gambiae s.l.; 46/46 PCR-identified were An. arabiensis)',hut_nights='54',nights_flag='printed',
  fed_flag='derived_pct',fed_includes_dead='yes',exit_flag='digitised',
  exit_definition="'Exophily (%) = (Ev/Et) x 100; Ev is the number of mosquitoes found in verandah. Et is the total number ... inside the hut and verandah'",
  d24_printed='NA',d72_printed='NA')
ywn=("Hut-nights: '54 collection nights from each of the six experimental huts', one hut per arm (no-IRS huts used). Fed: text prints per-hut proportions "
     "'of human blood-fed Anopheles' (control 13.3%, PN2 11.4%, PN3 7.5%), which equal the Fig 3 'Fed' bars and the printed PP (33.3%, 50%) with control 6 fed; "
     "but the text also says 26 of 235 Anopheles were blood-fed overall while these per-hut % sum to 19 (= human + mixed human/bovine meals), so the per-hut values may be human-fed only. "
     "Mosquitoes scored by location, unfed/blood-fed and dead/alive. Exited digitised from Fig 4 verandah segment. Control (45 collected, 6 fed, 13.3% verandah) is not a data_v7 arm. "
     "Deterrence not printed.")
add(arm_id='B44',n_collected='35',n_v7_match='yes',fed_total='4',fed_denominator='35',fed_pct_printed='11.4',pp_pct_printed='33.3',
    exited='12',exit_denominator='35',exit_pct_printed='NA',
    mort_consistency='ok: only % printed (immediate 20.0%, delayed 14.3% of survivors): 7 + 4 = 11 = data_v7 d24',
    quote_fed="'proportions of human blood-fed Anopheles collected from the control, PermaNet 2.0, PermaNet 3.0 and combined IRS-treated huts were 13.3% ..., 11.4% ..., 7.5% ... and 5.2%'; 'personal protection rates of PermaNet 2.0 and PermaNet 3.0 nets were 33.3% and 50%'",
    quote_entry='Fig 4 bar label 35',quote_exit='Fig 4 verandah segment approx. 34% (digitised)',notes='PermaNet 2.0 alone (no IRS). '+ywn,**yw)
add(arm_id='Q57',n_collected='40',n_v7_match='yes',fed_total='3',fed_denominator='40',fed_pct_printed='7.5',pp_pct_printed='50',
    exited='12',exit_denominator='40',exit_pct_printed='NA',
    mort_consistency='ok: only % printed (immediate 70.0%, delayed 41.7% of survivors): 28 + 5 = 33 = data_v7 d24',
    quote_fed="'... PermaNet 3.0 ... 7.5% (95% CI 0.0-15.7)'; 'personal protection rates of PermaNet 2.0 and PermaNet 3.0 nets were 33.3% and 50%'",
    quote_entry='Fig 4 bar label 40',quote_exit='Fig 4 verandah segment approx. 30% (digitised)',notes='PermaNet 3.0 alone (no IRS). '+ywn,**yw)

with open(OUT+'group_3_arms.csv','w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=COLS,quoting=csv.QUOTE_MINIMAL); w.writeheader(); w.writerows(rows)
print(len(rows))

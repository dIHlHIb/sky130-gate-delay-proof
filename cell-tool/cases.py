"""Frozen characterization grid. The proof parser does not see these tables."""
import json
from decimal import Decimal as D
from bind import DATA,bind,demand,CORNER
arcs={
    'inv_1':('A',''), 'inv_2':('A',''), 'buf_1':('A',''),
    'nand2_1':('A','B=1'), 'nor2_1':('B','A=0'),
    'nand3_1':('A','B=1,C=1'), 'nor3_1':('C','A=0,B=0'),
    'a21oi_1':('B1','A1=0,A2=1'), 'o21ai_1':('B1','A1=0,A2=1'),
    'a22oi_1':('B1','A1=0,A2=1,B2=1')
}
def readlib(name):
    return json.loads((DATA/(name+'.json')).read_text(),parse_float=D)
def checklib():
    d=readlib('common')
    demand(d['time_unit']=='1ns' and d['comp_attribute,capacitive_load_unit']==[1,'pf'],'units')
    template=d['lu_table_template,del_1_7_7']
    demand([template['variable_1'],template['variable_2']]==['input_net_transition','total_output_net_capacitance'],'axes')
    driver=readlib('base')['normalized_driver_waveform,driver_waveform_template']
    demand(driver['driver_waveform_name']=='ramp' and driver['index_1'][0]==D('.01') and
           driver['index_2']==[0,D('.5'),1] and driver['values'][0]==[0,D('.0083333333'),D('.016666667')],'ramp')
    for edge in ('rise','fall'):
        for k,v in [('input_threshold',50),('output_threshold',50),('slew_lower_threshold',20),('slew_upper_threshold',80)]:
            demand(d[f'{k}_pct_{edge}']==v,'threshold')
    op=readlib('base')['operating_conditions,'+CORNER]
    demand(op['voltage']==D('1.8') and op['temperature']==25,'corner')
def rows():
    checklib()
    for cell,(pin,side) in arcs.items():
        data=readlib(cell)
        out,=[k[4:] for k in data if k.startswith('pin,') and data[k]['direction']=='output']
        t=data['pin,'+out]['timing']
        arc,=[a for a in (t if isinstance(t,list) else [t]) if a['related_pin']==pin]
        demand('when' not in arc and arc['timing_type']=='combinational','arc')
        demand(arc['timing_sense'] in ('negative_unate','positive_unate'),'sense')
        raw=(DATA/(cell+'.spice')).read_bytes()
        for edge in ('rise','fall'):
            y='rise' if (edge=='rise')==(arc['timing_sense']=='positive_unate') else 'fall'
            demand(data['driver_waveform_'+edge]=='ramp','driver')
            table=arc['cell_'+y+',del_1_7_7']
            demand(table['index_1'][0]==D('.01') and len(table['index_2'])==7,'grid')
            demand(table['index_2']==arc['cell_fall,del_1_7_7']['index_2'],'loads')
            for idx in (2,4,6):
                load=format(table['index_2'][idx]*1000,'f').rstrip('0').rstrip('.')
                lib=format(table['values'][0][idx]*1000,'f')
                header,job=bind(raw,CORNER,pin+':'+edge,side,'10',load,out)
                meta=json.loads(header)
                demand(meta['cell']=='sky130_fd_sc_hd__'+cell and meta['output_edge']==y,'logic/arc')
                yield f'{cell}-{edge}-{idx}',header,job,lib

print(f"file.fasta > if file in the same folder.\nfull path: C\\folder\\file.fasta > outside the directory.")

seq = input("Enter the full path to FASTA file: ")
print('*'*20)

with open(seq,'r') as file:
    sequence = file.read()
    info, seq = sequence.split('\n',1)
    seq = seq.replace('\n', '')
    if len(seq) > 1000:
         seq = seq[:1000]

#Calculate C&G Content
def cg_content(template):
        return ((template.count('C') + template.count('G'))/len(template) * 100)
#Complementary DNA
def cdna(temp):
    complement = {
        'A':'T',
        'T':'A',
        'C':'G',
        'G':'C'
    }
    template = ''.join(
        complement[i]
        for i in temp
    )
    return template
#rcDNA - Reverse cDNA to get the reverse primer 
def reverse_seq(temp):
    rdna = ''
    for i in reversed(cdna(temp)):
        rdna += i
    return rdna 
#Calculate Tm
def melting_temperature(temp):
     return (2 * (temp.count('A') +temp.count('T'))+ (4 * (temp.count('G') +temp.count('C') ) ))
#Generate primers based on length (18:22) and C&G content and Tm
def primer_detector(temp):
    primers = []
    for i in range(len(temp)-100):
         for y in range(4):
            primer = temp[i:i+16+y] 
            if primer[-1] == 'G' or primer[-1] == 'C':
                if len(primer) < 17:
                    break
                elif 40 <= cg_content(primer)  <= 60 and 55< melting_temperature(primer) < 80:
                    primers.append(primer)
    return primers
#detect cross dimers
def dimer_detections(f_primer, r_primer):
        cdna_reverse = cdna(r_primer)
        for y in range(len(f_primer)-4):
                for i in range(int(len(f_primer)/4)):
                    if f_primer[y:y+4] in cdna_reverse:
                        return True
#self dimers 3' end
def self_dimers(primer):

    cdna_primer = cdna(primer)
    for i in range(len(primer)-3):
            if primer[-3:] == cdna_primer[i:i+3] :  
                return True                  


reversed_dna = reverse_seq(seq) #reverse complement DNA (Template for the reverse primers)
forward = primer_detector(seq)
reverse = primer_detector(reversed_dna)

#Candidate primers
cand_f = [] # Forward primers list
cand_r = [] # Reverse primers list
amplicon_sizes = []
#Filtering by Size and Tm compatibility 
for i in range(len(forward)):
    for y in range(len(reverse)):
        amplicon_size = seq.find(reverse_seq(reverse[y])) - seq.find(forward[i]) - len(forward[i])
        if abs(melting_temperature(forward[i]) - melting_temperature(reverse[y])) <= 2:
            if 100 < amplicon_size < 700:
                cand_f.append(forward[i])
                cand_r.append(reverse[y])
                amplicon_sizes.append(amplicon_size)
                break
#Remove Self-dimers
for i in range(len(cand_f)-1,-1,-1):
     if self_dimers(cand_f[i]):
          cand_f.remove(cand_f[i])
          cand_r.remove(cand_r[i])
          amplicon_sizes.remove(amplicon_sizes[i])
#Remove primers with cross dimers
for i in range(len(cand_f)-1,-1,-1):

    if dimer_detections(cand_f[i],cand_r[i]):
        cand_f.remove(cand_f[i])
        cand_r.remove(cand_r[i])
        amplicon_sizes.remove(amplicon_sizes[i])
#Print candidate primers
for i in range(len(cand_f)):
    print(f"forward: {cand_f[i]}, CG content: {cg_content(cand_f[i]):.2f}, Tm: {melting_temperature(cand_f[i])}, Length: {len(cand_f[i])}")
    print(f"Reverse: {cand_r[i]}, CG content: {cg_content(cand_r[i]):.2f}, Tm: {melting_temperature(cand_r[i])}, Length: {len(cand_r[i])}")
    start = seq.find(cand_f[i])
    end = seq.find(reverse_seq(cand_r[i]))
    print("Start:",start,"End:",end)
    print("Amplicon size",amplicon_sizes[i])
    print('*'*20)
    option= input("Type 'y' show another primer.\n")
    if option != 'y':
         break
    if i == len(cand_f):
         print("no more primers left.")
    
input()
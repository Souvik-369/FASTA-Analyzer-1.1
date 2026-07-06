### find \\
import csv
import os
import matplotlib.pyplot as plt
class FastaRecord:
    
    def __init__(self, header, sequence):
        self.header=header
        self.sequence=sequence.replace('\n','')
        self.base_count={}
        self.count_base()


    def count_base(self):
        for base in self.sequence:
            if base in self.base_count:
                self.base_count[base]+=1
            else:
                self.base_count[base]=1


    def length(self):
        return len(self.sequence)
    
    
    def gc_count(self):
        g=self.base_count.get('G',0)
        c=self.base_count.get('C',0)
        return g+c
    
    def gc_percentage(self):
        total=self.length()
        if total==0:
            return 0.0
        else:
            return ((self.gc_count())/total)*100
        

    def at_count(self):
        a=self.base_count.get('A',0)
        t=self.base_count.get('T',0)
        return a+t
    
    def at_percentage(self):
        total=self.length()
        if total==0:
            return 0.0
        else:
            return ((self.at_count())/total)*100
        

    def other_count(self):
        valid_base=('A', 'T', 'G', 'C')
        valid_total=0
        for base in valid_base:
            valid_total=valid_total+self.base_count.get(base,0) 
        return self.length()-valid_total
    

record=[]
sequence_line=[]
header=None

file_path = input("Enter FASTA file path: ")
extension = os.path.splitext(file_path)[1].lower()
allowed = [".fasta", ".fa", ".fna", ".fas", ".txt"]
if extension not in allowed:
    print("Unsupported file type!")
    exit()
## input file path
#file_path="C:/Users/hp/OneDrive/Desktop/prog/basic/ss.txt"
## open file as read mode
with open(file_path,'r') as file:

    for line in file:
        line=line.strip()

        if line=="":
            continue

        if line.startswith('>'):

            if header is not None:
                sequence="".join(sequence_line)
                record.append(FastaRecord(header,sequence))

            header=line[1:]
            sequence_line=[]
        else:
            sequence_line.append(line)

 # Save last sequence
if header is not None:
    sequence = "".join(sequence_line)
    record.append(FastaRecord(header, sequence))
longest = max(record, key=lambda rec: rec.length())
shortest = min(record, key=lambda rec: rec.length())

## save the output in a csv file
with open('output.csv', 'w', newline='') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(['Sequence Number', 'Header', 'Length', 'A', 'T', 'G', 'C', 'GC Count', 'GC %', 'AT Count', 'AT %', 'Other Bases'])
    
    for i, rec in enumerate(record, start=1):
        writer.writerow([i, rec.header, rec.length(), rec.base_count.get('A', 0), rec.base_count.get('T', 0), rec.base_count.get('G', 0), rec.base_count.get('C', 0), rec.gc_count(), round(rec.gc_percentage(), 2), rec.at_count(), round(rec.at_percentage(), 2), rec.other_count()])

    writer.writerow([])
    writer.writerow(['Longest Sequence', longest.header, longest.length()])
    writer.writerow(['Shortest Sequence', shortest.header, shortest.length()])
    writer.writerow(['Highest GC', max(record, key=lambda rec: rec.gc_percentage()).header, round(max(record, key=lambda rec: rec.gc_percentage()).gc_percentage(), 2)])
    writer.writerow(['Lowest GC', min(record, key=lambda rec: rec.gc_percentage()).header, round(min(record, key=lambda rec: rec.gc_percentage()).gc_percentage(), 2)])
    writer.writerow([])
    writer.writerow(['Total Sequences', len(record)])

## plot 3 graphs 

##1. plot % of GC bar chart
headers = [rec.header[:15] + '...' if len(rec.header) > 15 else rec.header for rec in record]

plt.figure(figsize=(10, 6))
plt.bar(headers, [rec.gc_percentage() for rec in record])
plt.xlabel('Sequence Headers')
plt.ylabel('GC Percentage')
plt.title('GC Percentage of Sequences')
plt.xticks(rotation=45, ha='right', fontsize=8)
plt.tight_layout()
plt.savefig('gc_percentage.png', dpi=150)

##2. plot bar chart of sequence length
headers = [rec.header[:15] + '...' if len(rec.header) > 15 else rec.header for rec in record]
plt.figure(figsize=(10, 6))
plt.bar(headers, [rec.length() for rec in record])
plt.xlabel('Sequence Headers')
plt.ylabel('Sequence Length')
plt.title('Length of Sequences')
plt.xticks(rotation=45, ha='right', fontsize=8)
plt.tight_layout()
plt.savefig('sequence_length.png', dpi=150)

# for i,rec in enumerate(record, start=1):
#     longest = max(record, key=lambda rec: rec.length())
#     print("=" * 60)
#     print(f"Sequence {i}")
#     print("  1. Header :", rec.header)
#     print("  2. Length :", rec.length())
#     print("  3. Base Count :", rec.base_count)
#     print("  4. GC Count :", rec.gc_count())
#     print("  5. GC % :", round(rec.gc_percentage(), 2))
#     print("  6. AT Count :", rec.at_count())
#     print("  7. AT % :", round(rec.at_percentage(), 2))
#     print("  8. Other Bases :", rec.other_count())
    
# print("9. Longest Sequence")
# print("Header :", longest.header)
# print("Length :", longest.length())

# print()

# print("10. Shortest Sequence")
# print("Header :", shortest.header)
# print("Length :", shortest.length())  
# print("Highest GC:", max(record, key=lambda rec: rec.gc_percentage()).header, "with GC %:", round(max(record, key=lambda rec: rec.gc_percentage()).gc_percentage(), 2))
# print("Lowest GC:", min(record, key=lambda rec: rec.gc_percentage()).header, "with GC %:", round(min(record, key=lambda rec: rec.gc_percentage()).gc_percentage(), 2))

# print("=" * 60)
# print("Total Sequences :", len(record))





#     print('1. Given sequence length is :',full_Seq.length())        # should print length of seq
#     print('2. All the bases are: ',full_Seq.base_count)     # should print {'A':2,'T':2,'G':2,'C':2,'N':2}
#     print('3. Total G+C is :',full_Seq.gc_count())      # should print 4
#     print("4. % of GC: ",full_Seq.gc_percentage())    # should print 40.0
#     print("5. other total : ",full_Seq.other_count())   
# print("=" )
# print("Total seq :", len(records))


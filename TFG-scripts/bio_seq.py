from collections import Counter
from bio_structs import DNA_CODONS, RNA_CODONS, NUCLEOTIDE_BASE, ER_SITES


class bio_seq:


    def __init__(self, seq="ATCG", seq_type="DNA", label="No Label"):
        """Inicialización y validación de la secuencia"""
        self.seq = seq.upper()
        self.label = label
        self.seq_type = seq_type
        self.is_valid = self.__validate()
        assert self.is_valid, f"La secuencia introducida no se corresponde con la estructura esperada para el tipo {self.seq_type}"


    """Valida la secuencia almacenada. Si no se especifica se asume que corresponde a ADN y que contiene ATGC. Si la variable label es RNA, valida que contenga AUGC"""
    def __validate(self):
        """Revisa que la secuencia almacenada se corresponda con el tipo de secuencia indicado"""
        return set(NUCLEOTIDE_BASE[self.seq_type]).issuperset(self.seq)


    def get_seq_biotype(self):
        """Devuelve el tipo de secuencia almacenada"""
        return self.seq_type


   
    def get_seq_info(self):
        """Devuelve un informe completo de las propiedades almacenadas para el objeto secuencia generado"""
        return f"[Etiqueta]: {self.label}\n[Secuencia]: {self.seq}\n[Biotipo]: {self.seq_type}\n[Longitud]: {len(self.seq)}"


    def store_new_seq(self, user_seq, seq_type="DNA"):
        """Almacena una nueva secuencia definida por el usuario"""
        seq = user_seq
        self.__init__(seq, seq_type, "New Stored Sequence")


    def countNucFrequency(self):
        """Cuenta la frecuencia de cada nucleótido en la secuencia indicada"""
        return dict(Counter(self.seq))


    def transcription(self):
        """ Transcripción: DNA -> RNA. Reemplaza Timina (T) por Uracilo (U)"""
        if self.seq_type == "DNA":
            return self.seq.replace("T", "U")
        return "Not a DNA sequence"
 
    def reverse_complement(self):
        """
        Cambia adenina por timina y guanina por citosina. Devuelve la nueva cadena generada invertida
        """
        if self.seq_type == "DNA":
            mapping = str.maketrans("ATGC", "TACG")
        else:
            mapping = str.maketrans("AUGC", "UACG")
        return self.seq.translate(mapping)[::-1]


    def change_seq_type(self):
        """
        Devuelve la secuencia transformada de RNA a DNA o vice versa. Sustituye U por T, o sustituye T por U.
        """
        if self.seq_type == "RNA":
            return self.seq.replace("U","T")
        else:
            return self.seq.replace("T","U")


    def translate_seq(self, init_pos = 0):
        """Traduce la cadena de DNA indicada en una secuencia aminoacídica"""
        if self.seq_type == "DNA":
            return [DNA_CODONS[self.seq[pos:pos + 3]] for pos in range(init_pos, len(self.seq) -2, 3)]
        else:
            return [RNA_CODONS[self.seq[pos:pos + 3]] for pos in range(init_pos, len(self.seq) -2, 3)]


    def find_first_ORF(self, promoter, miRseq):
        '''Dada una secuencia de DNA, un promotor dentro de la misma y una secuencia de miRNA, encuentra la primera ORF entre el promotor y el miRNA'''
        ORFs = []
        ORFs.append(self.find_ORFs(promoter, miRseq, 0))
        ORFs.append(self.find_ORFs(promoter, miRseq, 1))
        ORFs.append(self.find_ORFs(promoter, miRseq, 2))
        if ORFs[0]:
            return ORFs[0][0]
        elif ORFs[1]:
            return ORFs[1][0]
        elif ORFs[2]:
            return ORFs[2][0]
        else:
            return "No se han encontrado secuencias de miPEPs tras el promotor"



    def find_ORFs(self, promoter, miRseq, ORFstart):
        start_position = self.seq.find(promoter) + len (promoter) + ORFstart
        end_position = self.seq.find(miRseq) + len (miRseq)
        current_miPEP = []
        miPEPs = []


        for codon in range(start_position, end_position -2, 3):
            if self.seq[codon:codon+3] == "TAA" or self.seq[codon:codon+3] == "TAG" or self.seq[codon:codon+3] == "TGA":
                # STOP accumulating amino acids if _ -> STOP was fund
                if current_miPEP:
                    for p in current_miPEP:
                        miPEPs.append(p)
                    current_miPEP =  []
            else:
                #START accumulating amino acids if M -> START was found
                if self.seq[codon:codon+3] =="ATG":
                    current_miPEP.append("")
                for i in range(len(current_miPEP)):
                    current_miPEP[i] += self.seq[codon:codon+3]
        return miPEPs


   
    def ERsites(self, ER_seq):
        """Muestra si la secuencia tiene en su interior el sitio de corte de la Enzima de Restricción indicada. Requiere el nombre de la Enzima de Restricción"""
        tmpList = []
        for i in range(0, len(self.seq) - 2, 1):
            if self.seq[i:i+len(ER_SITES[ER_seq])] == ER_SITES[ER_seq]:
                tmpList.append(i)


        print(len(tmpList))
        if len(tmpList) == 0:
            return f"[ER_Site]: No se han encontrado puntos de corte para {ER_seq}"
        else:
            return f"[ER_Site]: Hay un punto de corte para {ER_seq} en la posicion {tmpList}"

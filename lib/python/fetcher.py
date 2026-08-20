# Name: fetcher.py
# Purpose: Retrieves various types of sequences from online resources, allowing us to stop
#    maintaining those data sets locally.

import sys
from urllib.request import urlopen
from urllib.parse import urlencode
import json
import time

import Configuration
config = Configuration.get_Configuration ('Configuration', 1)

# 
apiKey = ''
if config.has_key('SEQFETCH_API_KEY'):
    apiKey = config.get('SEQFETCH_API_KEY')
    
###--- functions ---###

def setApiKey(myApiKey):
    # set the API key that this module should use for NCBI communication
    global apiKey
    apiKey = myApiKey
    return

###--- classes ---###

# Base class for fetching sequences, not to be instantiated directly.
class SequenceFetcher:
    # maps a base to its complement
    BASE_COMPLEMENT = { 
      'a' : 't',
      't' : 'a',
      'c' : 'g',
      'g' : 'c',
      'n' : 'n',
      
      'A' : 'T',
      'T' : 'A',
      'C' : 'G',
      'G' : 'C',
      'N' : 'N' 
    }

    def complement (self, dna) :
        # Returns the complement of sequence 'dna'.
        # Assumes all characters in 'dna' appear as keys in BASE_COMPLEMENT.
        return ''.join([self.BASE_COMPLEMENT.get(b, b) for b in dna])

    def reverseComplement (self, dna) :
        # Returns the reverse complement of sequence 'dna'.  That is, it complements the 'dna'
        # string and then reverses it for the minus (-) strand.
        # Assumes all characters in 'dna' appear as keys in BASE_COMPLEMENT.
        return self.complement(dna)[::-1]

    def chunkString (self, s, n) :
        # Breaks string 's' up into lines of up to 'n' characters each.
        # Returns the resulting list of strings.
        return [s[i:i+n] for i in range(0, len(s), n)]

    def fetchById(self, id):
        # Returns the sequence corresponding to the given seq 'id'.
        return self._fetch(self.BASEURL % id)

    def _fetch (self, url, args = None) :
        # Read from the given 'url' (and passing along any extra 'args').
        # Returns the string that is read.
        if args:
            fd = urlopen(url, urlencode(args).encode('ascii'))
        else:
            fd = urlopen(url)
        s = fd.read()
        s = s.decode('utf-8')
        fd.close()
        return s

# Is a SequenceFetcher for reading from the UniProt resource.
class UniprotFetcher (SequenceFetcher) :
    BASEURL="https://www.uniprot.org/uniprot/%s.fasta"

# Is a SequenceFetcher for reading from the Entrez resource at NCBI.
class EntrezFetcher (SequenceFetcher) :
    # system time when the nextrequest from Entrez will be allowed (must have no more than 3 per second)
    # Note: This is a static variable, so it is shared across instances of this class.
    nextRequestTime = time.time()

    # number of seconds to wait between Entrez requests, ensuring we don't hit them too quickly (when using
    # an API key, we have a limit of 10 per second, across all seqfetch processes)
    timeDelay = 0.20        # allow roughly 5 attempts per second
    
    # ordering of databases for nucleotide sequences (some sequences are in one, some in another)
    nucleotideDbs = [ 'nuccore', 'nucest', 'nucgss', 'popset', 'protein' ]

    # ordering of databases for proteine sequences (some sequences are in one, some in another)
    proteinDbs = [ 'protein', 'popset', 'nuccore', 'nucest', 'nucgss']

    BASEURL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=<<db>>&id=%s&rettype=fasta&retmode=text&api_key=<<apiKey>>"
    
    def fetchById(self, id):
        # override the superclass method to have two pieces of Entrez-specific functionality:
        #    1. no more than 3 requests per second
        #    2. when we fail to get a sequence from one database, fall back and try the next (because some
        #        sequences are in one, some in another, etc.)

        if (id == None) or (len(id) < 2):
            raise Exception('Unrecognized ID "%s" (too short)' % str(id))
        
        dbs = self.nucleotideDbs
        if id[1].upper() == 'P':
            dbs = self.proteinDbs
        
        for db in dbs:
            now = time.time()
            if (now < self.nextRequestTime):
                time.sleep(self.nextRequestTime - now)
            
            self.nextRequestTime = now + self.timeDelay

            try:
                seq = self._fetch(self.BASEURL.replace('<<db>>', db).replace('<<apiKey>>', apiKey) % id)
                if (seq != None) and (seq.strip() != ''):
                    return seq
            except:
                pass

        raise Exception('Could not find sequence ID %s' % id)

# Is a SequenceFetcher for reading from the Ensembl resource.
class EnsemblFetcher (SequenceFetcher) :
    BASEURL = "http://rest.ensembl.org/sequence/id/%s?content-type=text/x-fasta"

# Is a SequenceFetcher for reading from the Ensembl resource.  (for CDNA sequences)
class EnsemblCdnaFetcher (SequenceFetcher) :
    BASEURL = "http://rest.ensembl.org/sequence/id/%s?type=cdna&content-type=text/x-fasta"

class MGVFetcher (SequenceFetcher) :
    BASEURL =  config.get('MGV_URL') + "/mgv_web_data/fetch.cgi"

    def fetchByCoordinates (self, id, chrom, start, end, strand, flank = 0) :
        idParts = id.split(":")
        if len(idParts) == 1:
            strain = idParts[0]
            id = ""
        else:
            strain = idParts[0]
            id = idParts[1]

        genomeArg = strainNameToPath.get(strain, None)
        if genomeArg is None:
            return "> Unknown genome: %s\n\n" % strain

        start = max(0, start - flank)
        end = end + flank

        flankMsg = "(%d bp flank included)" % flank if flank > 0 else ""

        # By convention, genomic sequence is returned from the + strand, even if the 
        # gene itself is on the minus strand. (I.e., do not reverse complement)
        header = "%s:%s %s:%s-%s (%s) %s" % (strain, id, chrom, start, end, "+", flankMsg)

        args = {
            "datatype" : "fasta",
            "descriptors" : json.dumps([{
                "header":header,
                "genome":genomeArg,
                "track":"assembly",
                "regions": "%s:%d-%d" % (chrom,start,end),
                "type":"dna",
                "reverse":False,
            }])
        }
        return self._fetch(self.BASEURL, args)

    def fetchById(self, id):
        return "> MGVFetcher: cannot fetch by ID. " + id
        

# Maps from a sequence database type to the class that should be used to fetch its sequences.
type2class = {
    "swissprot" : UniprotFetcher,
    "trembl"    : UniprotFetcher,
    "sptrembl"  : UniprotFetcher,
    "genbank"   : EntrezFetcher,
    "refseq"    : EntrezFetcher,
    "ensembl_mus_cdna" : EnsemblCdnaFetcher,
    "ensembl_mus_prot" : EnsemblFetcher,
    "straingene" : MGVFetcher,
    "mousegenome" : MGVFetcher,
}

strainNameToPath = {
    "129S1/SvImJ" : "mus_musculus_129s1svimj",
    "A/J" : "mus_musculus_aj",
    "AKR/J" : "mus_musculus_akrj",
    "BALB/cJ" : "mus_musculus_balbcj",
    "C3H/HeJ" : "mus_musculus_c3hhej",
    "C57BL/6J" : "mus_musculus_grcm39",
    "C57BL/6NJ" : "mus_musculus_c57bl6nj",
    "CAROLI/EiJ" : "mus_caroli",
    "CAST/EiJ" : "mus_musculus_casteij",
    "CBA/J" : "mus_musculus_cbaj",
    "DBA/2J" : "mus_musculus_dba2j",
    "FVB/NJ" : "mus_musculus_fvbnj",
    "JF1/MsJ" : "mus_musculus_molossinusjf1msj",
    "LP/J" : "mus_musculus_lpj",
    "NOD/ShiLtJ" : "mus_musculus_nodshiltj",
    "NZO/HlLtJ" : "mus_musculus_nzohlltj",
    "PWK/PhJ" : "mus_musculus_pwkphj",
    "SPRET/EiJ" : "mus_spretus",
    "WSB/EiJ" : "mus_musculus_wsbeij",
}

def fetch (arg) :
    # Fetch the sequence corresponding to the given sequence identification string (in 'arg').
    # Throws an Exception in case of any failure
    
    db,id,chr,start,end,strand,flank = arg.split("!")
    cls = type2class[db]
    fetcher = cls()
    
    # If no start coordinate, assume we will fetch by ID.
    if start == '':
        return fetcher.fetchById(id)

    else:
        return fetcher.fetchByCoordinates(
            id, chr, int(start), int(end), strand, (int(flank) if flank else 0))

def _test_ () :
    # Run automated tests using a set of pre-defined sequence identification strings, writing
    # to stdout.
    
    testcases = [
        "mousegenome!C57BL/6J:test!10!100015630!100015640!+!5",
        "mousegenome!C57BL/6J:test!10!100015630!100015640!-!5",
        "mousegenome!C57BL/6J:ENSMUSG00000015452!17!34597862!34600936!+!",
        "mousegenome!C57BL/6J:ENSMUSG00000015452!17!34597862!34600936!+!1000",
        "straingene!LP/J:MGP_LPJ_G0005986!2!107960568!107963398!+!",
        "straingene!C3H/HeJ:MGP_C3HHeJ_G0015595!1!6659883!6661925!+!",
        "ensembl_mus_cdna!ENSMUST00000105283!!!!!",
        "ensembl_mus_prot!ENSMUSP00000100920!!!!!",
        "refseq!NP_067486!!!!!",
        "genbank!AK134301!!!!!",
        "swissprot!P20826!!!!!",
        "trembl!A0A1W2P773!!!!!",
    ]
    print("===============Automated Tests==============")
    for arg in testcases:
        print("\n============================================")
        print(arg)
        print(fetch(arg))

# Invoke as a script with no arguments for automated tests or with a series of sequence
# identification strings to retrieve them and report to stdout.
if __name__ == "__main__":
     if len(sys.argv) > 1:
         for arg in sys.argv[1:]:
             print(fetch(arg.replace("|","!")))
     else:
         _test_()


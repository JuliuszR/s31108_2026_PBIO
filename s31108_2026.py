# Numer albumu: s31108
# data: 07-05-2026
# Opis: Generator sekwencji FASTA z konfigurowalnym rozkładem nukleotydów,
# transkrypcją, translacją oraz analizą okien przesuwnych (CSV + wykres).

import random
import csv

# Próba importu biblioteki do rysowania wykresów
try:
    import matplotlib.pyplot as plt

    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False


# 1. FUNKCJE PODSTAWOWE (WYMAGANE)
def generate_sequence(length: int, weights: tuple[float, float, float, float] = None) -> str:
    """Zwraca losową sekwencję DNA o zadanej długości.
    Opcjonalnie przyjmuje procent (A, C, G, T) dla konfigurowalnego rozkładu."""
    nucleotides = ['A', 'C', 'G', 'T']

    # Jeśli podano konkretny rozkład, używamy do losowania
    if weights:
        seq_list = random.choices(nucleotides, weights=weights, k=length)
    else:
        seq_list = random.choices(nucleotides, k=length)

    return ''.join(seq_list)


def calculate_stats(sequence: str) -> dict:
    """Zwraca słownik ze statystykami sekwencji
    Klucze: "A", "C", "G", "T", "GC" """
    # Zabezpieczenie przed znakami z dodanego imienia
    bio_chars = [n for n in sequence if n in "ACGT"]
    total = len(bio_chars)

    if total == 0:
        return {"A": 0.0, "C": 0.0, "G": 0.0, "T": 0.0, "GC": 0.0}

    stats = {n: (bio_chars.count(n) / total) * 100 for n in "ACGT"}
    stats["GC"] = stats["C"] + stats["G"]
    return stats


def insert_name(sequence: str, name: str) -> str:
    """Wstawia imię w losową pozycję sekwencji. Imię zapisane małymi literam """
    if not name:
        return sequence
    random_index = random.randint(0, len(sequence))
    # Sklejamy: fragment do wylosowanego indeksu + małe imię + reszta sekwencji
    return sequence[:random_index] + name.lower() + sequence[random_index:]


def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """Zwraca sformatowany rekord FASTA jako string """
    header_line = f">{seq_id} {description}".strip()

    fasta_lines = [header_line]
    # Pętla krocząca co line_width znaków (domyślnie 80)
    for i in range(0, len(sequence), line_width):
        fasta_lines.append(sequence[i:i + line_width])

    return "\n".join(fasta_lines)


def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100_000) -> int:
    """Pobiera od użytkownika liczbę całkowitą z zakresu. W przypadku błędu powtarza pytanie"""
    while True:
        try:
            value = int(input(prompt))
            if min_val <= value <= max_val:
                return value
            print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}].")
        except ValueError:
            print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}].")


# FUNKCJONALNOŚCI DODATKOWE
# 2. rozkład nukleotydów
def get_custom_nucleotide_distribution() -> tuple[float, float, float, float]:
    """Pobiera i waliduje procentowy rozkład nukleotydów od użytkownika."""
    while True:
        try:
            print("\nSkonfiguruj rozkład nukleotydów (suma musi wynosić 100).")
            p_A = float(input("Podaj % dla A: "))
            p_C = float(input("Podaj % dla C: "))
            p_G = float(input("Podaj % dla G: "))
            p_T = float(input("Podaj % dla T: "))

            if abs((p_A + p_C + p_G + p_T) - 100.0) < 0.001:
                return (p_A, p_C, p_G, p_T)
            else:
                print("Błąd: Suma wartości nie wynosi 100%. Spróbuj ponownie")
        except ValueError:
            print("Błąd: Wpisz poprawne wartosci")


#5. Tranksryocja in silico
def transcribe_in_silico(sequence: str) -> str:
    """Tworzy sekwencję mRNA (T na U)"""
    return sequence.replace('T', 'U')


# 6. Translacja
def translate_sequence(sequence: str) -> str:
    """Tłumaczy DNA na białko z użyciem standardowej tabeli kodonów."""
    codon_table = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
        'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
        'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
        'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
        'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '*', 'TAG': '*',
        'TGC': 'C', 'TGT': 'C', 'TGA': '*', 'TGG': 'W',
    }
    protein = []
    # Iteracja kodonami
    limit = len(sequence) - (len(sequence) % 3)
    for i in range(0, limit, 3):
        codon = sequence[i:i + 3]
        protein.append(codon_table.get(codon,
                                       '?'))  # '?' dla błędnych trójek
    return ''.join(protein)


# 7. analiza okien przesuwnych
def sliding_window_analysis(sequence: str, window_size: int, step: int, seq_id: str):
    """Oblicza GC-content, zapisuje oraz tworzy wykres"""
    if window_size > len(sequence):
        print(
            f"\n[Ostrzeżenie] Okno ({window_size}) jest większe od sekwencji ({len(sequence)}). Analiza okien pominięta.")
        return

    positions = []
    gc_values = []

    # Obliczenia GC-content w oknach przesuwnych
    for i in range(0, len(sequence) - window_size + 1, step):
        window = sequence[i:i + window_size]
        gc = (window.count('G') + window.count('C')) / window_size * 100
        positions.append(i + 1)
        gc_values.append(gc)

    # 1. Zapis do CSV
    csv_filename = f"{seq_id}_sliding_window.csv"
    with open(csv_filename, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(['pozycja_startu', 'gc_content'])
        for pos, gc in zip(positions, gc_values):
            writer.writerow([pos, f"{gc:.2f}"])
    print(f"\nZapisano dane do pliku CSV: {csv_filename}")

    # 2. Wykres (jeśli matplotlib zaciągniete)
    if MATPLOTLIB_AVAILABLE:
        plot_filename = f"{seq_id}_gc_plot.png"
        plt.figure(figsize=(10, 5))
        plt.plot(positions, gc_values, marker='.', linestyle='-', color='#1f77b4', linewidth=1.5)
        plt.title(f'GC-content wzdłuż sekwencji {seq_id}\n(okno={window_size}, krok={step})')
        plt.xlabel('Pozycja startu okna [bp]')
        plt.ylabel('GC-content [%]')
        plt.grid(True, linestyle='--', alpha=0.7)
        plt.tight_layout()
        plt.savefig(plot_filename)
        plt.close()
        print(f"Wygenerowano wykres GC-content: {plot_filename}")
    else:
        print("\nBład")


def main():
    length = validate_positive_int("Podaj długość sekwencji: ")

    while True:
        seq_id = input("Podaj ID sekwencji: ")
        if seq_id and not any(c.isspace() for c in seq_id):
            break
        print("Błąd: ID sekwencji nie może zawierać białych znaków i nie może być puste.")

    description = input("Podaj opis sekwencji: ")
    name = input("Podaj imię: ")

    # 1. Funkcjonalność dod.: Konfigurowalny rozkład nukleotydów
    use_custom = input("Czy chcesz skonfigurować własny rozkład nukleotydów? (t/n): ").strip().lower()
    weights = get_custom_nucleotide_distribution() if use_custom == 't' else None

    # Parametry okna przesuwnego dla wykresu
    window_size = validate_positive_int("Podaj wielkość okna przesuwnego do analizy GC (np. 10): ", 1, length)

    # Generowanie czystej sekwencji DNA
    clean_dna = generate_sequence(length, weights)
    stats = calculate_stats(clean_dna)

    # Przetwarzanie biologiczne (wykonywane na czystej sekwencji)
    mrna_seq = transcribe_in_silico(clean_dna)
    protein_seq = translate_sequence(clean_dna)

    # Analiza okien przesuwnych (CSV + Wykres)
    sliding_window_analysis(clean_dna, window_size, step=1, seq_id=seq_id)

    # Wstawienie imienia
    final_seq = insert_name(clean_dna, name)

    # Zapis do pliku Multi-FASTA
    fasta_filename = f"{seq_id}.fasta"
    with open(fasta_filename, 'w', encoding='utf-8') as f:
        # Zapisujemy zmodyfikowane DNA (z imieniem)
        f.write(format_fasta(seq_id, description, final_seq) + "\n\n")
        # Zapisujemy mRNA
        f.write(format_fasta(f"{seq_id}_mRNA", "Transkrypcja in silico", mrna_seq) + "\n\n")
        # Zapisujemy białko
        f.write(format_fasta(f"{seq_id}_Protein", "Translacja na białko", protein_seq) + "\n")

    # Wypisanie statystyk
    print(f"\nSekwencje zapisane do pliku: {fasta_filename}")
    print(f"\nStatystyki sekwencji DNA (n={length}):")
    print(f"  A: {stats['A']:.2f}%")
    print(f"  C: {stats['C']:.2f}%")
    print(f"  G: {stats['G']:.2f}%")
    print(f"  T: {stats['T']:.2f}%")
    print(f"  GC-content: {stats['GC']:.2f}%")


if __name__ == "__main__":
    main()